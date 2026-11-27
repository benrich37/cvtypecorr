"""LSQCollection sketch, revision 2 (2026-11-27, with the user's decisions). Planning prototype, not package code.

Changes from lsq_plan_v1.py:
- redox rows are fitted per electron (residual in V), other rows in eV;
- w = trust / (sigma_exp**2 + sigma_model**2), sigma_model = 0.03, sigma_exp = 0 when not listed;
- covariance is absolute (no absolute_sigma flag); chi2/dof is reported;
- leave-one-out prediction errors per reaction (closed form, = refit without the row);
- the corrections held fixed at fit time (the frame) are reported;
- DFT reaction energies can be assembled from per-species components at the reaction's level.
In the package, `dft_reaction_energy` and the `dft` table belong on Collection (rigid.py), so the rigid fit gets them too.
"""
from dataclasses import dataclass

import numpy as np
import scipy.linalg
from pymatgen.core import Composition

from cvtypecorr.data.rxn import Reaction, get_specie_charge, get_specie_name, remove_atomless_species
from cvtypecorr.fit.rigid import Collection

# sign of each DFT component in the energy that matches an experimental level (names agreed with the data plan)
LEVELS = {
    "H0K": {"E": 1, "ZPE": 1},
    "H298": {"E": 1, "ZPE": 1, "H_thermal": 1},
    "G298": {"E": 1, "ZPE": 1, "H_thermal": 1, "TS": -1},  # TS also carries the standard-state/activity terms
}


def dft_reaction_energy(rxn: Reaction, dft: dict) -> float:
    """sum(nu * species energy at rxn.level) over products minus reactants, e- skipped (electronless).

    dft: {name or (name, phase): {component: eV}}; keyed by (name, phase) when the reaction has rxn.phases (data plan).
    """
    level = LEVELS[getattr(rxn, "level", "G298")]
    phases = getattr(rxn, "phases", None)
    total = 0.0
    for sign, side in ((-1, rxn.reactants), (1, rxn.products)):
        for s, nu in remove_atomless_species(side):
            key = (s, phases[s]) if phases else s
            missing = set(level) - set(dft.get(key, {}))
            if missing:
                raise KeyError(f"{key} has no DFT {sorted(missing)} for level {getattr(rxn, 'level', 'G298')}")
            total += sign * nu * sum(k * dft[key][c] for c, k in level.items())
    return total


@dataclass
class LSQResult:
    species: list[str]             # free species, in the order of cov
    corrections: dict[str, float]
    frame: dict[str, float]        # corrections held fixed in this fit (references, H3O+, e-)
    residuals: dict[str, float]    # rxn.name -> corrected DFT minus experiment: V (E0) for redox rows, eV otherwise
    loo: dict[str, float]          # rxn.name -> leave-one-out prediction error, same units; nan for anchors
    leverage: dict[str, float]     # rxn.name -> hat-matrix diagonal; 1 = anchor (the row alone sets a correction)
    stderr: dict[str, float]
    cov: np.ndarray
    chi2: float
    dof: int


class LSQCollection(Collection):
    """Collection whose apply_* methods record reactions; fit() solves all species missing from corrections at once."""

    def __init__(self, corrections=None, v0=None):
        super().__init__(corrections, v0)
        self.rows: dict[str, tuple[Reaction, float]] = {}
        self.fitted: dict[str, float] = {}

    def apply_correction(self, rxn, dft_nrg, overwrite=None):
        if overwrite is not None:
            self.corrections.pop(overwrite, None)
        old = self.rows.get(rxn.name)
        if old is not None and (old[0].reactants, old[0].products) != (rxn.reactants, rxn.products):
            raise ValueError(f"A different reaction named {rxn.name!r} is already recorded")
        self.rows[rxn.name] = (rxn, dft_nrg)

    def fit(self, weights: dict[str, float] | None = None, sigma_model: float = 0.03) -> LSQResult:
        for s, c in self.fitted.items():
            if self.corrections.get(s) == c:
                del self.corrections[s]
        names = list(self.rows)
        rxns = [self.rows[n][0] for n in names]
        free = sorted({s for rxn in rxns for s, _ in rxn.reactants + rxn.products} - set(self.corrections))
        A = np.array([[Collection({s: 1.0}).get_reaction_correction(rxn, zero_on_missing=True) for s in free]
                      for rxn in rxns])
        b = np.array([rxn.delta_E - dft - self.get_reaction_correction(rxn, zero_on_missing=True)
                      for rxn, dft in self.rows.values()])
        # redox rows per electron: dividing by the signed electron count makes the residual corrected E0 - E0_exp (V)
        n = np.array([getattr(rxn, "electrons", 0) or 1 for rxn in rxns], float)
        A, b = A / n[:, None], b / n
        sig_exp = np.array([getattr(rxn, "delta_E_unc", None) or 0.0 for rxn in rxns]) / np.abs(n)
        weights = weights or {}
        if set(weights) - set(names) or any(v < 0 for v in weights.values()):
            raise ValueError("weights must be >= 0 and keyed by recorded reaction names")
        w = np.array([weights.get(k, 1.0) for k in names]) / (sig_exp**2 + sigma_model**2)
        rank = np.linalg.matrix_rank(A[w > 0])
        if rank < len(free):
            raise ValueError(_rank_report(free, A[w > 0], rank))
        sw = np.sqrt(w)
        U, sv, Vt = np.linalg.svd(sw[:, None] * A, full_matrices=False)
        c = Vt.T @ (U.T @ (sw * b) / sv)
        res = A @ c - b
        h = (U**2).sum(1)
        loo = np.where(h < 1 - 1e-9, res / np.where(h < 1 - 1e-9, 1 - h, 1), np.nan)
        cov = (Vt.T / sv**2) @ Vt
        frame = dict(self.corrections)
        self.corrections.update(zip(free, c))
        self.fitted = dict(zip(free, c))
        return LSQResult(free, dict(zip(free, c)), frame, dict(zip(names, res)), dict(zip(names, loo)),
                         dict(zip(names, h)), dict(zip(free, np.sqrt(np.diag(cov)))), cov,
                         float(w @ res**2), len(names) - len(free))


def _rank_report(free, A, rank):
    N = scipy.linalg.null_space(A)
    pivots = scipy.linalg.qr(A, pivoting=True, mode="r")[1]
    return (f"{len(free) - rank} combination(s) of corrections are not set by the reactions. "
            f"Shifts that change no reaction: {_named_shifts(free, A) or 'none by charge or element count'}. "
            f"Undetermined: {[s for s, v in zip(free, N) if np.abs(v).max() > 1e-8]}. "
            f"Grounding e.g. {[free[j] for j in pivots[rank:]]} makes the fit determined.")


def _named_shifts(free, A):
    try:
        comps = [Composition(get_specie_name(s)).as_dict() for s in free]
    except ValueError:
        comps = [{} for _ in free]
    labels = ["charge"] + sorted({el for c in comps for el in c})
    C = np.array([[get_specie_charge(s) for s in free]] + [[c.get(el, 0) for c in comps] for el in labels[1:]], float).T
    out = []
    for x in scipy.linalg.null_space(A @ C).T:
        if np.abs(C @ x).max() > 1e-9:
            x = x / x[np.abs(x).argmax()]
            out.append(" ".join(f"{v:+.3g}*{n}" for v, n in zip(x, labels) if abs(v) > 1e-9))
    return out
