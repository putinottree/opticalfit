import elli
import numpy as np
import pytest
from scipy.constants import c, e, epsilon_0, h, hbar

from optifit.engine import Layer, defaults, make_parameters
from optifit.transport import estimate_transport


def estimate(models, values=None, thickness=100):
    substrate = Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True))
    film = Layer("film", models, defaults(models, thickness))
    for key, value in (values or {}).items():
        film.parameters[key]["value"] = value
    params, mapping = make_parameters([substrate, film])
    return estimate_transport(film, 1, params, mapping)


@pytest.mark.parametrize("model, amplitude_key, gamma_key", [
    ("Drude", "Drude.A", "Drude.gamma"),
    ("Drude-Lorentz", "Drude-Lorentz.drude_A", "Drude-Lorentz.drude_gamma"),
    ("Drude energy (pyElli)", "Drude energy (pyElli).A", "Drude energy (pyElli).gamma"),
])
def test_energy_drude_dc_and_thickness(model, amplitude_key, gamma_key):
    result = estimate([model], {amplitude_key: 4, gamma_key: 0.2}, thickness=250)
    sigma = epsilon_0 * e / hbar * 4 / 0.2
    assert result.conductivity == pytest.approx(sigma)
    assert result.sheet_resistance == pytest.approx(1 / (sigma * 250e-9))
    assert result.total_available


def test_resistivity_units_and_multiple_oscillators():
    models = ["Drude", "Drude", "Drude resistivity (pyElli)", "Tauc-Lorentz"]
    result = estimate(models, {"Drude.A": 2, "Drude.gamma": 0.2,
                               "Drude#2.A": 1, "Drude#2.gamma": 0.5,
                               "Drude resistivity (pyElli).rho_opt": 0.01})
    expected = epsilon_0 * e / hbar * (2 / 0.2 + 1 / 0.5) + 100 / 0.01
    assert result.conductivity == pytest.approx(expected)
    assert result.sheet_resistance == pytest.approx(1 / (expected * 100e-9))
    assert result.total_available
    assert "符号" in result.detail


@pytest.mark.parametrize("model", ["Drude", "Drude energy (pyElli)", "Drude resistivity (pyElli)"])
def test_dc_estimate_matches_actual_pyeIli_epsilon2_low_energy(model):
    energy = 1e-8
    wavelength = h * c / (energy * e) * 1e9
    if model == "Drude":
        dispersion = elli.LorentzEnergy().add(A=1, E=0, gamma=0.1)
    elif model == "Drude energy (pyElli)":
        dispersion = elli.DrudeEnergy(A=1, gamma=0.1)
    else:
        dispersion = elli.DrudeResistivity(rho_opt=0.001, tau=10e-15)
    epsilon = dispersion.get_dielectric(np.array([wavelength]))[0]
    optical_sigma = epsilon_0 * energy * e / hbar * epsilon.imag
    assert optical_sigma == pytest.approx(estimate([model]).conductivity, rel=1e-10)


def test_unsupported_models_are_not_assumed_to_be_insulators():
    for model in ["Cauchy", "Tauc-Lorentz", "Cody-Lorentz", "Lorentz energy"]:
        result = estimate([model])
        assert result.conductivity is None
        assert result.sheet_resistance is None
        assert not result.total_available
        assert "不可计算" in result.detail


@pytest.mark.parametrize("model", ["Cody-Lorentz", "Tanguy", "Poles"])
def test_unknown_other_contributions_do_not_claim_total(model):
    result = estimate(["Drude", model])
    assert result.conductivity > 0
    assert result.sheet_resistance > 0
    assert not result.total_available
    assert "不能视为总电导率或总方阻" in result.detail


def test_zero_ir_pole_and_zero_drude_strength():
    result = estimate(["Drude", "Poles"], {"Drude.A": 0, "Poles.A_ir": 0})
    assert result.conductivity == 0
    assert result.sheet_resistance == float("inf")
    assert result.total_available


def test_distribution_and_roughness_are_explicit():
    result = estimate(["Drude"], {"roughness_nm": 3, "thickness_sigma_nm": 5})
    assert "不包含粗糙层" in result.detail
    assert "截断前位置参数" in result.detail
