"""Gaussian distribution of Lorentz resonance energies."""

import numpy as np
from scipy.special import wofz

from elli.dispersions.base_dispersion import Dispersion
from elli.utils import conversion_wavelength_energy


class BrendelBormann(Dispersion):
    """Return χ for the full-line Gaussian-weighted Lorentz integral.

    A_eV2 is the Lorentz numerator; E0_eV, gamma_eV and sigma_eV are in eV.
    sigma_eV is the standard deviation of the resonance-energy distribution.
    """

    single_params_template = {"A_eV2": 1.0, "E0_eV": 3.0, "gamma_eV": 0.3, "sigma_eV": 0.3}
    rep_params_template = {}

    def dielectric_function(self, lbda):
        p = self.single_params
        if not all(np.isfinite(v) for v in p.values()):
            raise ValueError("Brendel-Bormann 参数必须有限。")
        A, E0, gamma, sigma = (p[k] for k in ("A_eV2", "E0_eV", "gamma_eV", "sigma_eV"))
        if A < 0 or E0 <= 0 or gamma <= 0 or sigma < 0:
            raise ValueError("Brendel-Bormann 要求 A、sigma 非负，E0、gamma 大于零。")
        wavelength = np.asarray(lbda, dtype=float)
        if np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
            raise ValueError("波长必须是正的有限数值（nm）。")
        E = conversion_wavelength_energy(wavelength)
        if sigma == 0:
            return A / (E0**2 - E**2 - 1j * gamma * E)
        a = np.sqrt(E**2 + 1j * gamma * E)
        scale = np.sqrt(2) * sigma
        return (1j * np.sqrt(np.pi) * A / (2 * scale * a)
                * (wofz((a - E0) / scale) + wofz((a + E0) / scale)))
