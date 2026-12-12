import numpy as np
import pytest
from scipy.integrate import quad

from elli.utils import conversion_wavelength_energy
from optifit.dispersions.brendel_bormann import BrendelBormann
from optifit.dispersions.critical_point import CriticalPoint
from optifit.dispersions.fano import Fano
from optifit.dispersions.gervais import Gervais
from optifit.engine import Layer, defaults, fit, make_parameters, optical_constants, simulate
from optifit.material import load_material, material_json
from optifit.transport import estimate_transport


MODELS = ["Brendel-Bormann", "Fano", "Critical Point", "Gervais"]


def system(models):
    return [Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True)),
            Layer("film", models, defaults(models, 120))]


def evaluate(model, energy):
    return model.get_dielectric(np.asarray(conversion_wavelength_energy(energy)))


@pytest.mark.parametrize("energy", [0.6, 2.7, 3.5, 6.0])
def test_brendel_matches_independent_quadrature(energy):
    model = BrendelBormann(A_eV2=2, E0_eV=3, gamma_eV=0.4, sigma_eV=0.7)

    def integrand(x):
        weight = np.exp(-0.5 * ((x - 3) / 0.7)**2) / (np.sqrt(2 * np.pi) * 0.7)
        return 2 * weight / (x*x - energy*energy - 0.4j * energy)

    real = quad(lambda x: integrand(x).real, -np.inf, np.inf, epsabs=1e-10)[0]
    imag = quad(lambda x: integrand(x).imag, -np.inf, np.inf, epsabs=1e-10)[0]
    assert evaluate(model, energy) == pytest.approx(real + 1j * imag, abs=1e-9)


def test_brendel_zero_width_and_fano_large_q_approach_lorentz():
    E = np.array([1., 2., 3., 4.])
    expected = 2 / (3**2 - E**2 - 0.4j * E)
    brendel = BrendelBormann(A_eV2=2, E0_eV=3, gamma_eV=0.4, sigma_eV=0)
    fano = Fano(A_eV2=2, E0_eV=3, gamma_eV=0.4, q=1e8)
    np.testing.assert_allclose(evaluate(brendel, E), expected)
    np.testing.assert_allclose(evaluate(fano, E), expected, rtol=3e-8)


@pytest.mark.parametrize("dimension", [0, 1, 2, 3])
def test_cp_dimension_phase_and_bandwidth(dimension):
    E = np.array([1., 2., 3., 4.])
    p = dict(A=1, E0_eV=3, gamma_eV=0.3, dimension=dimension, phase_rad=0)
    base = evaluate(CriticalPoint(**p, bandwidth_eV=5), E)
    assert np.isfinite(base).all()
    assert np.any(base.imag > 0)
    assert not np.allclose(base, evaluate(CriticalPoint(**{**p, "phase_rad": 0.5}, bandwidth_eV=5), E))
    changed = evaluate(CriticalPoint(**p, bandwidth_eV=2), E)
    if dimension in (0, 1):
        np.testing.assert_allclose(base, changed)
    else:
        assert not np.allclose(base, changed)


@pytest.mark.parametrize("model", [
    BrendelBormann(),
    Fano(q=1.5),
    CriticalPoint(dimension=0, phase_rad=0.3),
    CriticalPoint(dimension=1, phase_rad=0.3),
    CriticalPoint(dimension=2, phase_rad=0.3),
    CriticalPoint(dimension=3, phase_rad=0.3),
    Gervais(TO_eV=2.0, LO_minus_TO_eV=0.4, gamma_TO_eV=0.2, gamma_LO_eV=0.3),
])
def test_real_part_matches_independent_kk_integral(model):
    energy = 1.8
    boundary = 30.0

    def imag(x):
        return float(evaluate(model, x).imag) if x > 0 else 0

    principal = quad(lambda x: x * imag(x) / (x + energy), 0, boundary,
                     weight="cauchy", wvar=energy, epsabs=1e-8, limit=500)[0]
    tail = quad(lambda x: x * imag(x) / (x*x - energy*energy),
                boundary, np.inf, epsabs=1e-8, limit=500)[0]
    assert float(evaluate(model, energy).real) == pytest.approx(2 * (principal + tail) / np.pi, abs=2e-6)


def test_gervais_factors_multiply_and_other_terms_are_added():
    layers = system(["Gervais", "Gervais", "Drude"])
    layers[1].parameters["eps_inf"]["value"] = 4
    layers[1].parameters["Gervais#2.TO_eV"]["value"] = 0.3
    p, m = make_parameters(layers)
    wavelengths = np.array([600., 800., 1200.])
    actual = optical_constants(1, layers, p, m, wavelengths)[1]
    g1 = Gervais().get_dielectric(wavelengths)
    g2 = Gervais(TO_eV=0.3).get_dielectric(wavelengths)
    E = conversion_wavelength_energy(wavelengths)
    np.testing.assert_allclose(actual, 4 * (1 + g1) * (1 + g2) - 1 / (E**2 + 0.1j * E))


def test_gervais_equal_damping_reduces_to_lorentz():
    E = np.array([0.05, 0.1, 0.2])
    response = evaluate(Gervais(TO_eV=0.1, LO_minus_TO_eV=0.02,
                                gamma_TO_eV=0.01, gamma_LO_eV=0.01), E)
    np.testing.assert_allclose(response, (0.12**2 - 0.1**2) / (0.1**2 - E**2 - 0.01j * E))


@pytest.mark.parametrize("model", MODELS)
def test_new_model_roundtrip_fit_and_transport(model):
    layers = system([model])
    for layer in layers:
        for spec in layer.parameters.values():
            spec["vary"] = False
    key = {"Brendel-Bormann": "A_eV2", "Fano": "A_eV2", "Critical Point": "A",
           "Gervais": "TO_eV"}[model]
    name = f"{model}.{key}"
    true = layers[1].parameters[name]["value"]
    wavelengths = np.linspace(600, 1600, 65)
    if model == "Gervais":
        wavelengths = np.linspace(6000, 20000, 80)
    p, m = make_parameters(layers)
    target = simulate(layers, p, m, wavelengths)
    n, eps = optical_constants(1, layers, p, m, wavelengths)
    data = material_json(layers[1], {name: p[m[(1, name)]].value for name in layers[1].parameters},
                         wavelengths, n, eps)
    restored = load_material(data.encode())
    rp, rm = make_parameters([layers[0], restored])
    np.testing.assert_allclose(optical_constants(1, [layers[0], restored], rp, rm, wavelengths)[1], eps)
    assert estimate_transport(restored, 1, rp, rm).conductivity is None

    layers[1].parameters[name].update(value=true * 0.9, vary=True)
    result, m = fit(layers, {k: (wavelengths, v) for k, v in target.items()})
    assert result.params[m[(1, name)]].value == pytest.approx(true, rel=2e-4)


@pytest.mark.parametrize("model", MODELS)
def test_bound_oscillator_with_drude_does_not_override_dc(model):
    layers = system(["Drude", model])
    p, m = make_parameters(layers)
    result = estimate_transport(layers[1], 1, p, m)
    reference = system(["Drude"])
    rp, rm = make_parameters(reference)
    expected = estimate_transport(reference[1], 1, rp, rm)
    assert result.conductivity == pytest.approx(expected.conductivity)
    assert result.sheet_resistance == pytest.approx(expected.sheet_resistance)
    assert result.total_available


@pytest.mark.parametrize("model,changes", [
    ("Brendel-Bormann", {"A_eV2": 1.2, "E0_eV": 3.2, "gamma_eV": 0.4, "sigma_eV": 0.5}),
    ("Fano", {"A_eV2": 1.2, "E0_eV": 3.2, "gamma_eV": 0.4, "q": 7}),
    ("Critical Point", {"A": 1.2, "E0_eV": 3.2, "gamma_eV": 0.4,
                        "bandwidth_eV": 6, "phase_rad": 0.1}),
    ("Gervais", {"TO_eV": 0.11, "LO_minus_TO_eV": 0.03,
                 "gamma_TO_eV": 0.011, "gamma_LO_eV": 0.011}),
])
def test_each_parameter_reaches_simulated_spectrum(model, changes):
    layers = system([model])
    wavelength = np.linspace(6000, 20000, 80) if model == "Gervais" else np.linspace(600, 1600, 80)
    p, m = make_parameters(layers)
    baseline = simulate(layers, p, m, wavelength)["T"]
    for key, value in changes.items():
        altered = p.copy()
        altered[m[(1, f"{model}.{key}")]].value = value
        assert np.max(np.abs(simulate(layers, altered, m, wavelength)["T"] - baseline)) > 1e-8, key


def test_cp_dimension_must_be_discrete_and_fixed():
    layers = system(["Critical Point"])
    dimension = layers[1].parameters["Critical Point.dimension"]
    dimension["value"] = 1.5
    with pytest.raises(ValueError, match="维度须固定"):
        make_parameters(layers)
    dimension.update(value=2, vary=True)
    with pytest.raises(ValueError, match="维度须固定"):
        make_parameters(layers)
    dimension.update(value=1, vary=False)
    layers[1].parameters["Critical Point.bandwidth_eV"]["vary"] = True
    with pytest.raises(ValueError, match="0D/1D 不使用带宽参数"):
        make_parameters(layers)


@pytest.mark.parametrize("model", [
    BrendelBormann(E0_eV=1, sigma_eV=1), Fano(q=1.5),
    *(CriticalPoint(dimension=d, phase_rad=0.5) for d in range(4)), Gervais(),
])
def test_bound_oscillators_have_no_finite_dc_term(model):
    a = 1e-7 * float(evaluate(model, 1e-7).imag)
    b = 1e-10 * float(evaluate(model, 1e-10).imag)
    assert abs(b) < 0.1 * abs(a)


def test_nonpassive_gervais_is_not_silently_clipped():
    layers = system(["Gervais"])
    layers[1].parameters["Gervais.gamma_LO_eV"]["value"] = 0.005
    p, m = make_parameters(layers)
    with pytest.raises(ValueError, match="被动介质"):
        optical_constants(1, layers, p, m, conversion_wavelength_energy(np.array([0.2])))
