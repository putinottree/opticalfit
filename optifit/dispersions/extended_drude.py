"""Extended Drude dispersion with an arctangent-dependent damping rate."""

import numpy as np
from scipy.constants import e, epsilon_0, hbar

from elli.dispersions.base_dispersion import Dispersion
from elli.utils import conversion_wavelength_energy


class ExtendedDrude(Dispersion):
    """Image-defined EDR susceptibility, without a background dielectric term.

    All parameters are energies in eV; pyElli wavelengths are in nm.
    ``plasma_eV`` is the plasma energy, not its square. The frequency-dependent
    damping alone does not ensure KK
    consistency. Add a background dielectric constant separately.
    """

    single_params_template = {
        "plasma_eV": 1.5,
        "gamma_low_eV": 0.1,
        "gamma_high_eV": 0.4,
        "crossover_eV": 1.0,
        "width_eV": 0.4,
    }
    rep_params_template = {}

    def _checked_params(self):
        p = self.single_params
        if not all(np.isfinite(p[name]) for name in self.single_params_template):
            raise ValueError("EDR 参数必须是有限数值。")
        if p["plasma_eV"] < 0 or p["crossover_eV"] < 0:
            raise ValueError("EDR 等离子体能量和交叉能量必须非负。")
        if min(p["gamma_low_eV"], p["gamma_high_eV"], p["width_eV"]) <= 0:
            raise ValueError("EDR 两端阻尼和过渡宽度必须大于零。")
        return p

    def damping(self, energy_eV):
        """Return Γ(E) in eV for nonnegative photon energy E in eV."""
        p = self._checked_params()
        energy = np.asarray(energy_eV, dtype=float)
        if np.any(~np.isfinite(energy)) or np.any(energy < 0):
            raise ValueError("EDR 光子能量必须是非负有限数值。")
        # Equivalent to (atan((E-crossover)/width) + π/2)/π, without cancellation.
        fraction = np.arctan2(p["width_eV"], p["crossover_eV"] - energy) / np.pi
        return p["gamma_low_eV"] * (1 - fraction) + p["gamma_high_eV"] * fraction

    def dielectric_function(self, lbda):
        p = self._checked_params()
        wavelength = np.asarray(lbda, dtype=float)
        if np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
            raise ValueError("EDR 波长必须是正的有限数值（nm）。")
        energy = conversion_wavelength_energy(wavelength)
        gamma = self.damping(energy)
        return -(p["plasma_eV"] ** 2) / (energy**2 + 1j * energy * gamma)

    def dc_conductivity(self):
        """Return the extrapolated free-carrier DC conductivity in S/m."""
        p = self._checked_params()
        gamma_zero = self.damping(0.0)
        return float(epsilon_0 * e / hbar * p["plasma_eV"] ** 2 / gamma_zero)
