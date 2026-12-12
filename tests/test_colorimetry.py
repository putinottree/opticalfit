import numpy as np
import pytest

from optifit.colorimetry import ColorResult, VISIBLE_NM, compare_colors, spectral_color


def test_d65_white_black_and_gray():
    white = spectral_color(VISIBLE_NM, np.ones_like(VISIBLE_NM))
    black = spectral_color(VISIBLE_NM, np.zeros_like(VISIBLE_NM))
    gray = spectral_color(VISIBLE_NM, np.full_like(VISIBLE_NM, 0.5))
    assert white.xyz == pytest.approx([0.9504, 1, 1.0888], abs=0.0003)
    assert white.lab == pytest.approx([100, 0, 0], abs=1e-8)
    assert white.hex_color == "#FFFFFF"
    assert not white.out_of_gamut
    assert black.lab == pytest.approx([0, 0, 0])
    assert black.hex_color == "#000000"
    assert gray.lab == pytest.approx([76.0693, 0, 0], abs=0.0001)
    assert gray.hex_color == "#BCBCBC"


def test_same_spectrum_on_different_grids_and_color_difference():
    coarse = np.arange(380.0, 781.0, 10.0)
    fine_signal = (VISIBLE_NM - 380) / 400
    coarse_signal = (coarse - 380) / 400
    measured = spectral_color(coarse, coarse_signal)
    fitted = spectral_color(VISIBLE_NM, fine_signal)
    delta, de = compare_colors(measured, fitted)
    assert delta == pytest.approx([0, 0, 0], abs=1e-9)
    assert de == pytest.approx(0, abs=1e-9)

    greener = spectral_color(VISIBLE_NM, 1 - fine_signal)
    delta, de = compare_colors(greener, fitted)
    assert delta == pytest.approx(fitted.lab - greener.lab)
    assert delta[1] > 0
    assert de > 0


def test_ciede2000_published_reference_pair():
    # Sharma, Wu and Dalal (2005), supplementary test pair 1.
    measured = ColorResult(np.zeros(3), np.array([50, 2.6772, -79.7751]), np.zeros(3), False)
    fitted = ColorResult(np.zeros(3), np.array([50, 0, -82.7485]), np.zeros(3), False)
    delta, de = compare_colors(measured, fitted)
    assert delta == pytest.approx([0, -2.6772, -2.9734])
    assert de == pytest.approx(2.0425, abs=0.0001)


def test_out_of_gamut_color_is_flagged_and_display_clipped():
    blue = spectral_color(VISIBLE_NM, ((VISIBLE_NM >= 440) & (VISIBLE_NM <= 470)).astype(float))
    assert blue.out_of_gamut
    assert blue.hex_color.startswith("#") and len(blue.hex_color) == 7


@pytest.mark.parametrize(
    "wavelength, values, message",
    [
        ([400, 780], [0.5, 0.5], "完整覆盖"),
        ([380, 760], [0.5, 0.5], "完整覆盖"),
        ([379, 401, 780], [0.5, 0.5, 0.5], "间距"),
        ([380, 400, 400, 780], [0.5] * 4, "严格递增"),
        ([380, 780], [0.5, np.nan], "有限"),
        ([380, 780], [0.5, 1.1], "0–1"),
    ],
)
def test_invalid_spectra_are_not_extrapolated(wavelength, values, message):
    with pytest.raises(ValueError, match=message):
        spectral_color(wavelength, values)


def test_maximum_spacing_is_allowed():
    wavelength = np.arange(380.0, 781.0, 20.0)
    result = spectral_color(wavelength, np.full_like(wavelength, 0.5))
    assert result.lab[0] == pytest.approx(76.0693, abs=0.0001)
