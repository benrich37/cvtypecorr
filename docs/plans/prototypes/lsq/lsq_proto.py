"""Scratch prototype of the planned LSQCollection (planning only, not for the repo)."""
from dataclasses import dataclass
import numpy as np
import scipy.linalg
from cvtypecorr.fit.rigid import Collection


@dataclass
class LSQResult:
    species: list
    corrections: dict
    residuals: dict      # rxn.name -> corrected DFT minus experiment (eV)
    leverage: dict       # rxn.name -> hat-matrix diagonal; 1 = row alone fixes a correction, residual 0 by construction
    stderr: dict
    cov: np.ndarray
    chi2: float
    dof: int


class LSQCollection(Collection):
    def __init__(self, corrections=None, v0=None):
        super().__init__(corrections, v0)
        self.rows = {}        # rxn.name -> (rxn, raw dft energy)
        self.fitted = set()   # species the last fit() solved for; free again on the next fit()

    def apply_correction(self, rxn, dft_nrg, overwrite=None):
        if overwrite is not None:
            self.corrections.pop(overwrite, None)
        old = self.rows.get(rxn.name)
        if old is not None and (old[0].reactants, old[0].products) != (rxn.reactants, rxn.products):
            raise ValueError(f"A different reaction named {rxn.name!r} is already in the fit")
        self.rows[rxn.name] = (rxn, dft_nrg)

    def fit(self, weights=None, absolute_sigma=False):
        for s in self.fitted:
            self.corrections.pop(s, None)
        names = list(self.rows)
        free = sorted({s for rxn, _ in self.rows.values() for s, _ in rxn.reactants + rxn.products} - set(self.corrections))
        # A[i, j]: coefficient of free species j in reaction i, from the rigid sign convention (products +, reactants -)
        A = np.array([[Collection({s: 1.0}).get_reaction_correction(self.rows[n][0], zero_on_missing=True) for s in free] for n in names])
        b = np.array([rxn.delta_E - dft - self.get_reaction_correction(rxn, zero_on_missing=True) for rxn, dft in self.rows.values()])
        w = np.array([1.0 if weights is None else weights.get(n, 1.0) for n in names])
        if np.linalg.matrix_rank(A[w > 0]) < len(free):
            N = scipy.linalg.null_space(A[w > 0])
            undetermined = [s for s, row in zip(free, N) if np.abs(row).max() > 1e-8]
            piv = scipy.linalg.qr(A[w > 0], pivoting=True, mode="r")[1]
            r = np.linalg.matrix_rank(A[w > 0])
            raise ValueError(f"{N.shape[1]} correction combination(s) are not determined by the reactions; "
                             f"undetermined: {undetermined}; grounding e.g. {[free[j] for j in piv[r:]]} resolves it")
        sw = np.sqrt(w)
        U, sv, Vt = np.linalg.svd(sw[:, None] * A, full_matrices=False)
        c = Vt.T @ ((U.T @ (sw * b)) / sv)
        res = A @ c - b
        chi2, dof = float(w @ res**2), len(names) - len(free)
        cov = (Vt.T / sv**2) @ Vt
        if not absolute_sigma:
            cov = cov * (chi2 / dof if dof > 0 else np.nan)
        self.corrections.update(dict(zip(free, c)))
        self.fitted = set(free)
        return LSQResult(free, dict(zip(free, c)), dict(zip(names, res)), dict(zip(names, (U**2).sum(1))),
                         dict(zip(free, np.sqrt(np.diag(cov)))), cov, chi2, dof)
