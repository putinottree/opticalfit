"""Causal complex Fano-like oscillator."""

import numpy as np

from elli.dispersions.base_dispersion import Dispersion
from elli.utils import conversion_wavelength_energy


class Fano(Dispersion):
    """Return a real-time-symmetric, complex Fano-like susceptibility.

    A_eV2, E0_eV and gamma_eV are the Lorentz strength, resonance and width;
    q is dimensionless. A continuum may be needed for nonnegative total loss.
    """

    single_params_template = {"A_eV2": 1.0, "E0_eV": 3.0, "gamma_eV": 0.3, "q": 10.0}
    rep_params_template = {}

    def dielectric_function(self, lbda):
        p = self.single_params
        if not all(np.isfinite(v) for v in p.values()):
            raise ValueError("Fano 参数必须有限。")
        A, E0, gamma, q = (p[k] for k in ("A_eV2", "E0_eV", "gamma_eV", "q"))
        if A < 0 or E0 <= 0 or gamma <= 0:
            raise ValueError("Fano 要求 A 非负，E0、gamma 大于零。")
        wavelength = np.asarray(lbda, dtype=float)
        if np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
            raise ValueError("波长必须是正的有限数值（nm）。")
        E = conversion_wavelength_energy(wavelength)
        numerator = ((q**2 - 1) + 2j * q * E / E0) / (q**2 + 1)
        return A * numerator / (E0**2 - E**2 - 1j * gamma * E)
