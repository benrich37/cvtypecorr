"""Simultaneous weighted least-squares fit of species corrections (plan: docs/plans/least_squares.md)."""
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
    frame: dict[str, float]        # corrections held fixed in this fit (references, H3O+, e-, anything set by hand)
    residuals: dict[str, float]    # rxn.name -> corrected minus experiment: V per electron (redox), eV otherwise
    loo: dict[str, float]          # rxn.name -> refit without the row and predict it, same units; nan for anchors
    leverage: dict[str, float]     # rxn.name -> hat-matrix diagonal; 1 = anchor (the row alone sets a correction)
    stderr: dict[str, float]
    cov: np.ndarray
    chi2: float
    dof: int


class LSQCollection(Collection):
    """Collection whose apply_* methods record reactions; fit() solves all species missing from corrections at once.

    The inherited apply_redox_correction and apply_acid_correction still do their conversions and end in
    apply_correction, which here only records the row. Read corrections after fit().
    """

    def __init__(self, corrections=None, v0=None, dft=None):
        super().__init__(corrections, v0, dft)
        self.rows: dict[str, tuple[Reaction, float]] = {}  # rxn.name -> (rxn, raw DFT reaction energy)
        self.fitted: dict[str, float] = {}                 # what the last fit() wrote into corrections

    def apply_correction(self, rxn, dft_nrg=None, overwrite=None):
        if overwrite is not None:
            self.corrections.pop(overwrite, None)
        old = self.rows.get(rxn.name)
        same = lambda r: (r.reactants, r.products, r.phases, r.level)  # a gas and an aq row of one species differ only in phases
        if old is not None and same(old[0]) != same(rxn):
            raise ValueError(f"A different reaction named {rxn.name!r} is already recorded")
        self.rows[rxn.name] = (rxn, self.dft_reaction_energy(rxn) if dft_nrg is None else dft_nrg)

    def fit(self, weights: dict[str, float] | None = None, sigma_model: float = 0.03) -> LSQResult:
        """Fit every species of the recorded rows that is not in corrections, and write the result into corrections.

        Row weight = trust / (sigma_exp**2 + sigma_model**2), in each row's unit (V per electron for redox rows,
        eV otherwise); sigma_exp = rxn.delta_E_unc / |electrons|, 0 when not listed. weights: {rxn.name: trust},
        default 1, 0 drops a row.
        """
        # held fixed: everything but what the last fit solved for (unless set by hand since); corrections untouched
        # until the fit succeeds
        fixed = {s: c for s, c in self.corrections.items() if s not in self.fitted or self.fitted[s] != c}
        names = list(self.rows)
        rxns = [self.rows[n][0] for n in names]
        free = sorted({s for rxn in rxns for s, _ in rxn.reactants + rxn.products} - set(fixed))
        A = np.array([[Collection({s: 1.0}).get_reaction_correction(rxn, zero_on_missing=True) for s in free]
                      for rxn in rxns])
        b = np.array([rxn.delta_E - dft - Collection(fixed).get_reaction_correction(rxn, zero_on_missing=True)
                      for rxn, dft in self.rows.values()])
        # per electron: dividing a redox row by its signed electron count makes its residual E0_corrected - E0_exp (V)
        n = np.array([getattr(rxn, "electrons", 0) or 1 for rxn in rxns], float)
        A, b = A / n[:, None], b / n
        sig2 = (np.array([rxn.delta_E_unc or 0.0 for rxn in rxns]) / n) ** 2 + sigma_model**2
        weights = weights or {}
        if set(weights) - set(names) or any(v < 0 for v in weights.values()):
            raise ValueError("weights must be >= 0 and keyed by recorded reaction names")
        if np.any(sig2 == 0):
            raise ValueError("sigma_model must be > 0 when a row has no delta_E_unc")
        w = np.array([weights.get(k, 1.0) for k in names]) / sig2
        rank = np.linalg.matrix_rank(A[w > 0])
        if rank < len(free):
            raise ValueError(_rank_report(free, A[w > 0], rank))
        sw = np.sqrt(w)
        U, sv, Vt = np.linalg.svd(sw[:, None] * A, full_matrices=False)
        c = Vt.T @ (U.T @ (sw * b) / sv)
        res = A @ c - b
        h = (U**2).sum(1)
        anchor = h > 1 - 1e-9
        loo = np.where(anchor, np.nan, res / np.where(anchor, 1, 1 - h))  # closed form = refit without the row
        cov = (Vt.T / sv**2) @ Vt  # absolute: sigma_model is a stated error
        self.fitted = dict(zip(free, c.tolist()))
        self.corrections.update(self.fitted)
        return LSQResult(free, dict(self.fitted), fixed, dict(zip(names, res)), dict(zip(names, loo)),
                         dict(zip(names, h)), dict(zip(free, np.sqrt(np.diag(cov)))), cov,
                         float(w @ res**2), int((w > 0).sum()) - len(free))


def _rank_report(free, A, rank):
    N = scipy.linalg.null_space(A)
    pivots = scipy.linalg.qr(A, pivoting=True, mode="r")[1]
    return (f"{len(free) - rank} combination(s) of corrections are not set by the reactions. "
            f"Shifts that change no reaction: {_named_shifts(free, A) or 'none by charge or element count'}. "
            f"Undetermined: {[s for s, v in zip(free, N) if np.abs(v).max() > 1e-8]}. "
            f"Grounding e.g. {[free[j] for j in pivots[rank:]]} makes the fit determined.")


def _named_shifts(free, A):
    """Combinations of charge and element-count shifts (c_s += x . counts(s)) that leave every row unchanged."""
    try:
        comps = [Composition(get_specie_name(s)).as_dict() for s in free]
    except ValueError:
        comps = [{} for _ in free]
    labels = ["charge"] + sorted({el for c in comps for el in c})
    C = np.array([[get_specie_charge(s) for s in free]] + [[c.get(el, 0) for c in comps] for el in labels[1:]], float).T
    keep = []  # labels in order, minus those that are combinations of earlier ones on the free species
    for j in range(C.shape[1]):
        if np.linalg.matrix_rank(C[:, keep + [j]]) > len(keep):
            keep.append(j)
    out = []
    for x in scipy.linalg.null_space(A @ C[:, keep]).T:  # independent columns: one entry per distinct shift
        x = x / x[np.abs(x).argmax()]
        out.append(" ".join(f"{v:+.3g}*{labels[j]}" for v, j in zip(x, keep) if abs(v) > 1e-9))
    return out
