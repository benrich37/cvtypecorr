from dataclasses import dataclass
import numpy as np
import scipy.linalg
from pymatgen.core import Composition
from cvtypecorr.data.rxn import Reaction, get_specie_charge, get_specie_name
from cvtypecorr.fit.rigid import Collection


@dataclass
class LSQResult:
    species: list[str]             # free species, in the order of cov
    corrections: dict[str, float]
    residuals: dict[str, float]    # rxn.name -> corrected DFT minus experiment (eV, on the delta_E scale)
    leverage: dict[str, float]     # rxn.name -> hat-matrix diagonal; 1 = this reaction alone sets a correction
    stderr: dict[str, float]
    cov: np.ndarray
    chi2: float                    # sum of w * residual**2
    dof: int                       # reactions minus free species


class LSQCollection(Collection):
    """Collection whose apply_* methods record reactions; fit() solves all species missing from corrections at once."""

    def __init__(self, corrections=None, v0=None):
        super().__init__(corrections, v0)
        self.rows: dict[str, tuple[Reaction, float]] = {}  # rxn.name -> (rxn, raw DFT energy)
        self.fitted: dict[str, float] = {}                 # what the last fit() wrote; free again in the next fit()

    def apply_correction(self, rxn, dft_nrg, overwrite=None):
        if overwrite is not None:
            self.corrections.pop(overwrite, None)
        old = self.rows.get(rxn.name)
        if old is not None and (old[0].reactants, old[0].products) != (rxn.reactants, rxn.products):
            raise ValueError(f"A different reaction named {rxn.name!r} is already recorded")
        self.rows[rxn.name] = (rxn, dft_nrg)  # the same name again (a re-run notebook cell) replaces it

    def fit(self, weights: dict[str, float] | None = None, absolute_sigma: bool = False) -> LSQResult:
        for s, c in self.fitted.items():
            if self.corrections.get(s) == c:  # keep a species the user grounded after the last fit
                del self.corrections[s]
        names = list(self.rows)
        free = sorted({s for rxn, _ in self.rows.values() for s, _ in rxn.reactants + rxn.products}
                      - set(self.corrections))
        A = np.array([[Collection({s: 1.0}).get_reaction_correction(self.rows[n][0], zero_on_missing=True)
                       for s in free] for n in names])
        b = np.array([rxn.delta_E - dft - self.get_reaction_correction(rxn, zero_on_missing=True)
                      for rxn, dft in self.rows.values()])
        weights = weights or {}
        if set(weights) - set(names) or any(v < 0 for v in weights.values()):
            raise ValueError("weights must be >= 0 and keyed by recorded reaction names")
        w = np.array([weights.get(n, 1.0) for n in names])
        rank = np.linalg.matrix_rank(A[w > 0])     # structural rank, before weighting
        if rank < len(free):
            raise ValueError(_rank_report(free, A[w > 0], rank))
        sw = np.sqrt(w)
        U, sv, Vt = np.linalg.svd(sw[:, None] * A, full_matrices=False)
        c = Vt.T @ (U.T @ (sw * b) / sv)
        res = A @ c - b
        chi2, dof = float(w @ res**2), len(names) - len(free)
        cov = (Vt.T / sv**2) @ Vt
        if not absolute_sigma:
            cov = cov * (chi2 / dof if dof else np.nan)
        self.corrections.update(zip(free, c))
        self.fitted = dict(zip(free, c))
        return LSQResult(free, dict(zip(free, c)), dict(zip(names, res)), dict(zip(names, (U**2).sum(1))),
                         dict(zip(free, np.sqrt(np.diag(cov)))), cov, chi2, dof)

    def uncertainty_weights(self, sigma_model: float, sigma_missing: float | None = None) -> dict[str, float]:
        """w = 1/(sigma_exp**2 + sigma_model**2) per row; sigma_exp = rxn.delta_E_unc (data plan)."""
        out = {}
        for name, (rxn, _) in self.rows.items():
            s = rxn.delta_E_unc if rxn.delta_E_unc is not None else sigma_missing
            if s is None:
                raise ValueError(f"{name!r} has no delta_E_unc: pass sigma_missing")
            out[name] = 1.0 / (s**2 + sigma_model**2)
        return out


def _rank_report(free, A, rank):
    N = scipy.linalg.null_space(A)
    pivots = scipy.linalg.qr(A, pivoting=True, mode="r")[1]
    return (f"{len(free) - rank} combination(s) of corrections are not set by the reactions. "
            f"Shifts that change no reaction: {_named_shifts(free, A) or 'none by charge or element count'}. "
            f"Undetermined: {[s for s, v in zip(free, N) if np.abs(v).max() > 1e-8]}. "
            f"Grounding e.g. {[free[j] for j in pivots[rank:]]} makes the fit determined.")


def _named_shifts(free, A):
    """Combinations of the charge and element-count shifts (over the free species) that change no recorded reaction."""
    try:
        comps = [Composition(get_specie_name(s)).as_dict() for s in free]
    except ValueError:  # names pymatgen cannot parse, e.g. Patty's phase tags "H2O(g)": report charge only
        comps = [{} for _ in free]
    labels = ["charge"] + sorted({el for c in comps for el in c})
    C = np.array([[get_specie_charge(s) for s in free]] + [[c.get(el, 0) for c in comps] for el in labels[1:]], float).T
    out = []
    for x in scipy.linalg.null_space(A @ C).T:
        if np.abs(C @ x).max() > 1e-9:  # shortcut: dependent columns of C can repeat a shift; fine for a message
            x = x / x[np.abs(x).argmax()]
            out.append(" ".join(f"{v:+.3g}*{n}" for v, n in zip(x, labels) if abs(v) > 1e-9))
    return out
