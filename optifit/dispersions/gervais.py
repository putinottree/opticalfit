"""Factorized LO/TO optical-phonon response."""

import numpy as np

from elli.dispersions.base_dispersion import Dispersion
from elli.utils import conversion_wavelength_energy


class Gervais(Dispersion):
    """Return one factor minus one; multiply (1 + χ) for multiple modes.

    LO energy is TO_eV + LO_minus_TO_eV. Both linewidths are independent.
    """

    single_params_template = {"TO_eV": 0.1, "LO_minus_TO_eV": 0.02,
                              "gamma_TO_eV": 0.01, "gamma_LO_eV": 0.01}
    rep_params_template = {}

    def dielectric_function(self, lbda):
        p = self.single_params
        if not all(np.isfinite(v) for v in p.values()):
            raise ValueError("Gervais 参数必须有限。")
        TO, delta, gamma_to, gamma_lo = (p[k] for k in
            ("TO_eV", "LO_minus_TO_eV", "gamma_TO_eV", "gamma_LO_eV"))
        if TO <= 0 or delta < 0 or gamma_to <= 0 or gamma_lo <= 0:
            raise ValueError("Gervais 要求 TO 和阻尼大于零，LO_minus_TO 非负。")
        wavelength = np.asarray(lbda, dtype=float)
        if np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
            raise ValueError("波长必须是正的有限数值（nm）。")
        E = conversion_wavelength_energy(wavelength)
        denominator = TO**2 - E**2 - 1j * gamma_to * E
        return ((TO + delta)**2 - E**2 - 1j * gamma_lo * E) / denominator - 1
