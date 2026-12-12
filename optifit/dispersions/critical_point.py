"""Finite-bandwidth, mirrored critical-point susceptibility."""

import numpy as np

from elli.dispersions.base_dispersion import Dispersion
from elli.utils import conversion_wavelength_energy


class CriticalPoint(Dispersion):
    """Analytic 0D/1D/2D/3D CP with mirrored branches and optional phase.

    E0_eV, gamma_eV and bandwidth_eV are in eV. The dimensionless strength A
    uses 1 eV as the energy reference for the dimension-dependent powers.
    The bandwidth cuts off the 2D and 3D branches.
    """

    single_params_template = {"A": 1.0, "E0_eV": 3.0, "gamma_eV": 0.3,
                              "bandwidth_eV": 5.0, "phase_rad": 0.0, "dimension": 3}
    rep_params_template = {}

    def dielectric_function(self, lbda):
        p = self.single_params
        if not all(np.isfinite(v) for v in p.values()):
            raise ValueError("Critical Point 参数必须有限。")
        A, E0, gamma, width, phase, dimension = (p[k] for k in
            ("A", "E0_eV", "gamma_eV", "bandwidth_eV", "phase_rad", "dimension"))
        if A < 0 or E0 <= 0 or gamma <= 0 or width <= 0 or dimension not in (0, 1, 2, 3):
            raise ValueError("Critical Point 要求 A 非负、能量和带宽为正，维度为 0、1、2 或 3。")
        wavelength = np.asarray(lbda, dtype=float)
        if np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
            raise ValueError("波长必须是正的有限数值（nm）。")
        E = conversion_wavelength_energy(wavelength)

        def branch(z):
            if dimension == 0:
                return 1 / z
            if dimension == 1:
                return z**-0.5
            if dimension == 2:
                return -np.log(z / (z + width))
            return np.sqrt(z + width) - np.sqrt(z)

        return A * (np.exp(1j * phase) * branch(E0 - E - 1j * gamma)
                    + np.exp(-1j * phase) * branch(E0 + E + 1j * gamma))
