import elli
import numpy as np
import pytest

from optifit.data import read_spectrum
from optifit.engine import MODELS, Layer, defaults, fit, make_parameters, optical_constants, simulate


def substrate():
    return Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True))


def test_bare_glass_and_lossless_multilayer_energy():
    layers = [substrate()]
    params, mapping = make_parameters(layers)
    spectra = simulate(layers, params, mapping, np.array([400.0, 600.0]))
    np.testing.assert_allclose(spectra["T"], 12 / 13)
    np.testing.assert_allclose(spectra["Rf"], 1 / 13)
    np.testing.assert_allclose(spectra["Rb"], 1 / 13)

    layers += [Layer("film", ["Cauchy"], defaults(["Cauchy"], 120))]
    layers[1].parameters["Cauchy.n0"]["value"] = 2.0
    params, mapping = make_parameters(layers)
    spectra = simulate(layers, params, mapping, np.linspace(400, 800, 20))
    np.testing.assert_allclose(spectra["Rf"] + spectra["T"], 1, atol=1e-12)
    np.testing.assert_allclose(spectra["Rb"] + spectra["T"], 1, atol=1e-12)


def test_absorbing_substrate_attenuation_and_reverse_reflection():
    layers = [substrate(), Layer("film", ["Cauchy"], defaults(["Cauchy"], 100))]
    layers[0].parameters["Cauchy.k0"]["value"] = 0.01
    layers[1].parameters["Cauchy.n0"]["value"] = 2.0
    params, mapping = make_parameters(layers)
    spectrum = simulate(layers, params, mapping, np.array([500.0]))
    assert spectrum["T"][0] < 1e-50
    assert abs(spectrum["Rf"][0] - spectrum["Rb"][0]) > 0.01


def test_incoherent_stack_matches_phase_average_for_absorbing_films():
    layers = [substrate(), Layer("film1", ["Cauchy"], defaults(["Cauchy"], 80)),
              Layer("film2", ["Cauchy"], defaults(["Cauchy"], 135))]
    layers[1].parameters["Cauchy.n0"]["value"] = 2.0
    layers[1].parameters["Cauchy.k0"]["value"] = 0.15
    layers[2].parameters["Cauchy.n0"]["value"] = 1.8
    p, mapping = make_parameters(layers)
    wavelength = np.array([550.0])
    spectrum = simulate(layers, p, mapping, wavelength)
    air = elli.Cauchy(n0=1).get_mat()
    glass = elli.Cauchy(n0=1.5).get_mat()
    films = [elli.Layer(elli.Cauchy(n0=2, k0=0.15).get_mat(), 80),
             elli.Layer(elli.Cauchy(n0=1.8).get_mat(), 135)]
    averages = {"T": [], "Rf": [], "Rb": []}
    for offset in np.arange(100) * (550 / (2 * 1.5 * 100)):
        stack = films + [elli.Layer(glass, 1e6 + offset)]
        forward = elli.Structure(air, stack, air).evaluate(wavelength, 0, solver=elli.Solver2x2)
        backward = elli.Structure(air, list(reversed(stack)), air).evaluate(wavelength, 0, solver=elli.Solver2x2)
        averages["T"].append(forward.T[0])
        averages["Rf"].append(forward.R[0])
        averages["Rb"].append(backward.R[0])
    for channel in averages:
        assert spectrum[channel][0] == pytest.approx(np.mean(averages[channel]), abs=1e-10)


@pytest.mark.parametrize("model", [model for model in MODELS if model != "Tabulated n,k"])
def test_each_model_is_finite(model):
    layers = [substrate(), Layer("film", [model], defaults([model], 100))]
    params, mapping = make_parameters(layers)
    spectrum = simulate(layers, params, mapping, np.linspace(410, 790, 12))
    assert all(np.isfinite(value).all() for value in spectrum.values())


def test_combined_models_and_physical_drude():
    layer = Layer("film", ["Cauchy", "Drude"], defaults(["Cauchy", "Drude"], 100))
    layers = [substrate(), layer]
    params, mapping = make_parameters(layers)
    wavelength = np.array([600.0])
    _, epsilon = optical_constants(1, layers, params, mapping, wavelength)
    energy = 1239.841984 / wavelength[0]
    expected = 1.5**2 - 1 / (energy**2 + 0.1j * energy)
    np.testing.assert_allclose(epsilon, expected, rtol=1e-6)


def test_joint_fit_recovers_thickness_and_index():
    layers = [substrate(), Layer("film", ["Cauchy"], defaults(["Cauchy"], 125))]
    layers[0].parameters["Cauchy.n0"]["vary"] = False
    layers[1].parameters["Cauchy.n0"]["value"] = 2.0
    p, mapping = make_parameters(layers)
    w = np.linspace(400, 900, 80)
    target = simulate(layers, p, mapping, w)
    layers[1].parameters["thickness"]["value"] = 110
    layers[1].parameters["Cauchy.n0"]["value"] = 1.8
    result, mapping = fit(layers, {name: (w, values) for name, values in target.items()})
    assert result.params[mapping[(1, "thickness")]].value == pytest.approx(125, abs=1e-3)
    assert result.params[mapping[(1, "Cauchy.n0")]].value == pytest.approx(2, abs=1e-5)


def test_data_units_and_validation():
    x, y = read_spectrum(b"wavelength,reflectance\n0.6,20\n0.4,10\n", "µm", "%")
    np.testing.assert_allclose(x, [400, 600])
    np.testing.assert_allclose(y, [0.1, 0.2])
    for data in [b"400,0.2\n400,0.3", b"400,0.2\n500,bad", b"400,0.2\n500,10"]:
        with pytest.raises(ValueError):
            read_spectrum(data)
