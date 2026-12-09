"""CIE D65/2° colour from bounded reflectance or transmittance spectra."""

from dataclasses import dataclass
from functools import lru_cache

import colour
import numpy as np
from scipy.integrate import trapezoid


VISIBLE_NM = np.arange(380.0, 781.0)
MAX_SPACING_NM = 20.0


@lru_cache(maxsize=1)
def _reference():
    shape = colour.SpectralShape(380, 780, 1)
    cmfs = colour.MSDS_CMFS["CIE 1931 2 Degree Standard Observer"].copy().align(shape).values
    illuminant = colour.SDS_ILLUMINANTS["D65"].copy().align(shape).values
    weights = illuminant[:, None] * cmfs
    scale = trapezoid(weights[:, 1], VISIBLE_NM)
    white = trapezoid(weights, VISIBLE_NM, axis=0) / scale
    return weights, scale, colour.XYZ_to_xy(white)


@dataclass(frozen=True)
class ColorResult:
    xyz: np.ndarray
    lab: np.ndarray
    rgb: np.ndarray
    out_of_gamut: bool

    @property
    def hex_color(self):
        codes = np.rint(np.clip(self.rgb, 0, 1) * 255).astype(int)
        return "#{:02X}{:02X}{:02X}".format(*codes)


def visible_wavelengths(wavelength):
    """Keep the samples in and immediately surrounding the visible range."""
    left = max(0, np.searchsorted(wavelength, VISIBLE_NM[0], side="right") - 1)
    right = min(len(wavelength) - 1, np.searchsorted(wavelength, VISIBLE_NM[-1], side="left"))
    return wavelength[left:right + 1]


def spectral_color(wavelength, values):
    """Integrate over the full visible range without extrapolating measurements."""
    w = np.asarray(wavelength, dtype=float)
    s = np.asarray(values, dtype=float)
    if w.ndim != 1 or s.shape != w.shape or len(w) < 2:
        raise ValueError("波长与强度必须为长度相同的一维数据。")
    if not np.isfinite(w).all() or not np.isfinite(s).all() or np.any(np.diff(w) <= 0):
        raise ValueError("波长必须严格递增，且波长和强度均须有限。")
    if np.any((s < -1e-10) | (s > 1 + 1e-10)):
        raise ValueError("色度计算要求强度在 0–1 范围内。")
    if w[0] > VISIBLE_NM[0] or w[-1] < VISIBLE_NM[-1]:
        raise ValueError("光谱必须完整覆盖 380–780 nm；不会外推缺失波段。")
    if np.any(np.diff(visible_wavelengths(w)) > MAX_SPACING_NM):
        raise ValueError(f"380–780 nm 内相邻测量点间距不能超过 {MAX_SPACING_NM:g} nm。")
    sample = np.interp(VISIBLE_NM, w, np.clip(s, 0, 1))
    weights, scale, white_xy = _reference()
    xyz = trapezoid(weights * sample[:, None], VISIBLE_NM, axis=0) / scale
    lab = colour.XYZ_to_Lab(xyz, illuminant=white_xy)
    rgb = colour.XYZ_to_sRGB(xyz, illuminant=white_xy, chromatic_adaptation_transform="Bradford")
    # The standard sRGB matrices and reference white are rounded; allow their
    # small numerical mismatch so an ideal D65 white is not flagged as out of gamut.
    gamut = bool(np.any(rgb < -1e-4) or np.any(rgb > 1 + 1e-4))
    return ColorResult(xyz=np.asarray(xyz), lab=np.asarray(lab), rgb=np.asarray(rgb), out_of_gamut=gamut)


def compare_colors(measured, fitted):
    """Return ΔL*, Δa*, Δb* as fitted minus measured and CIEDE2000."""
    return fitted.lab - measured.lab, float(colour.difference.delta_E_CIE2000(measured.lab, fitted.lab))
