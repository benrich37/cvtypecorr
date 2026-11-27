import numpy as np
from cvtypecorr.data.rxn import get_specie_charge, get_specie_name
from cvtypecorr.data.rxn import (
    Reaction, RedoxReaction, ThermoReaction, 
    v0_SHE_CANDLE, eq_pot_to_electronless_reduction_energy, 
    electronless_reduction_energy_to_eq_pot, 
    AcidDeprotReaction,
    pka_to_delta_g,
    remove_atomless_species,
)

# sign of each per-species DFT component in the energy that matches a target's rxn.level (agreed with the data plan)
LEVELS = {
    "H0K": {"E": 1, "ZPE": 1},
    "H298": {"E": 1, "ZPE": 1, "H_thermal": 1},
    "G298": {"E": 1, "ZPE": 1, "H_thermal": 1, "TS": -1},  # TS also carries the standard-state/activity terms
}

class Collection:
    def __init__(self, corrections: dict[str, float] | None = None, v0: float | None = None, dft: dict | None = None):
        """dft: optional per-species DFT components, {name or (name, phase): {"E", "ZPE", "H_thermal", "TS": eV}}."""
        if corrections is None:
            corrections = {}
        if v0 is None:
            v0 = v0_SHE_CANDLE
        self.corrections = corrections
        self.v0 = v0
        self.dft = {} if dft is None else dft


    def get_reaction_correction(self, rxn: Reaction, zero_on_missing: bool = False):
        return self._get_reaction_correction(rxn.reactants, rxn.products, zero_on_missing=zero_on_missing)
    
    def charge_states(self, label: str) -> list[tuple[float, float]]:
        """(charge, correction) of every correction with the same base name as label, e- excluded, sorted by charge."""
        base = get_specie_name(label)
        return sorted((get_specie_charge(s), c) for s, c in self.corrections.items() if s != "e-" and get_specie_name(s) == base)

    def get_correction(self, label: str, q: float | None = None) -> float:
        """corrections[label] if q is None; else linear in q between the charge states, clamped at the ends."""
        if q is None:
            return self.corrections[label]
        states = self.charge_states(label)
        if not states:
            raise KeyError(f"no correction for any charge state of {get_specie_name(label)}")
        return float(np.interp(q, *zip(*states)))  # np.interp clamps outside the range and returns a lone state as is

    def _get_reaction_correction(self, reactants, products, zero_on_missing: bool):
        corr = 0.0
        for sign, collection in zip([-1, 1], [reactants, products]):
            for specie, coef, *q in collection:  # (label, coeff) or (label, coeff, q) for a charge-weighted label
                try:
                    corr += sign*self.get_correction(specie, *q)*coef
                except KeyError:
                    if not zero_on_missing:
                        raise ValueError(f"Specie {specie} not found in corrections collection") from None
        return corr

    def apply_correction(self, rxn: Reaction, dft_nrg: float | None = None, overwrite: str | None = None):
        if dft_nrg is None:
            dft_nrg = self.dft_reaction_energy(rxn)
        e_err = dft_nrg - rxn.delta_E
        if not overwrite is None:
            self.corrections.pop(overwrite, None)
        missing_reactants = [specie for specie in rxn.reactants if not specie[0] in self.corrections]
        missing_products = [specie for specie in rxn.products if not specie[0] in self.corrections]
        n_missing = len(missing_products) + len(missing_reactants)
        if n_missing > 1:
            raise ValueError(f"Rigid correction can only apply fit correction at a time (currently missing {missing_reactants} and {missing_products})")
        e_err_remaining = e_err + self.get_reaction_correction(rxn, zero_on_missing=True)
        missing_specie = (missing_products + missing_reactants)[0][0]
        missing_coef = (missing_products + missing_reactants)[0][1]
        coef = -1 if len(missing_products) else 1
        self.corrections[missing_specie] = coef*(1/missing_coef)*e_err_remaining

    def apply_redox_correction(self, rxn: RedoxReaction, dft_eq_pot: float | None = None, dft_electronless_reduction_energy: float | None = None, overwrite: str | None = None):
        n_elec = rxn.electrons
        # neither given: apply_correction takes the electronless energy from the DFT table
        if dft_eq_pot is not None and dft_electronless_reduction_energy is not None:
            raise ValueError("Must provide only one of dft_eq_pot or dft_electronless_reduction_energy, not both")
        elif dft_eq_pot is not None:
             dft_electronless_reduction_energy = eq_pot_to_electronless_reduction_energy(dft_eq_pot, n_elec, self.v0)
        rxn.v0 = self.v0
        self.corrections["e-"] = 0.0
        self.apply_correction(rxn, dft_electronless_reduction_energy, overwrite=overwrite)

    def apply_acid_correction(self, rxn: AcidDeprotReaction, dft_pka: float | None = None, overwrite: str | None = None):
        # no pKa given: apply_correction takes the DFT dG from the table directly (no pKa round trip)
        dft_delta_g = None if dft_pka is None else pka_to_delta_g(dft_pka, n_protons=1, T=rxn.T)
        self.apply_correction(rxn, dft_delta_g, overwrite=overwrite)

    def dft_reaction_energy(self, rxn: Reaction) -> float:
        """Raw DFT reaction energy at rxn.level from self.dft: products minus reactants, e- skipped (electronless).

        Species are keyed (name, rxn.phases[name]) when rxn.phases is set, else by name. A missing component raises.
        """
        level = LEVELS[rxn.level]
        total = 0.0
        for sign, side in ((-1, rxn.reactants), (1, rxn.products)):
            for specie, coef in remove_atomless_species(side):
                if not coef:  # FormationReaction can leave zero-coefficient terms, which carry no phase
                    continue
                key =(specie, rxn.phases[specie]) if rxn.phases else specie
                missing = set(level) - set(self.dft.get(key, {}))
                if missing:
                    raise KeyError(f"{key} has no DFT {sorted(missing)} for level {rxn.level}")
                total += sign * coef * sum(k * self.dft[key][c] for c, k in level.items())
        return total