import elli
import numpy as np
import pytest
from scipy.integrate import quad_vec
from scipy.special import ndtr

from optifit.engine import Layer, defaults, fit, make_parameters, simulate
from optifit.material import load_material, material_json


def system():
    glass = Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True))
    film = Layer("film", ["Cauchy"], defaults(["Cauchy"], 120))
    film.parameters["Cauchy.n0"]["value"] = 2.0
    return [glass, film]


@pytest.mark.parametrize("polarization,k", [("p", 0), ("s", 1)])
def test_oblique_matches_coherent_substrate_phase_average(polarization, k):
    layers = system()
    layers[1].parameters["Cauchy.k0"]["value"] = 0.1
    p, m = make_parameters(layers)
    wavelength = np.array([550.])
    simulated = simulate(layers, p, m, wavelength, angle=55, polarization=polarization)
    air = elli.Cauchy(n0=1).get_mat()
    glass = elli.Cauchy(n0=1.5).get_mat()
    film = elli.Layer(elli.Cauchy(n0=2, k0=.1).get_mat(), 120)
    cos_theta = np.sqrt(1 - (np.sin(np.deg2rad(55)) / 1.5)**2)
    period = 550 / (2 * 1.5 * cos_theta)
    forward_r, backward_r, forward_t = [], [], []
    for offset in np.arange(120) * period / 120:
        stack = [film, elli.Layer(glass, 1e6 + offset)]
        f = elli.Structure(air, stack, air).evaluate(wavelength, 55, solver=elli.Solver2x2)
        b = elli.Structure(air, list(reversed(stack)), air).evaluate(wavelength, 55, solver=elli.Solver2x2)
        forward_r.append(f.R_matrix[0, k, k])
        forward_t.append(f.T_matrix[0, k, k])
        backward_r.append(b.R_matrix[0, k, k])
    assert simulated["Rf"][0] == pytest.approx(np.mean(forward_r), abs=1e-10)
    assert simulated["T"][0] == pytest.approx(np.mean(forward_t), abs=1e-10)
    assert simulated["Rb"][0] == pytest.approx(np.mean(backward_r), abs=1e-10)


def test_unpolarized_is_intensity_mean_and_lossless():
    layers = system()
    p, m = make_parameters(layers)
    w = np.linspace(400, 800, 12)
    s = simulate(layers, p, m, w, 60, "s")
    q = simulate(layers, p, m, w, 60, "p")
    un = simulate(layers, p, m, w, 60, "unpolarized")
    for channel in un:
        np.testing.assert_allclose(un[channel], (s[channel] + q[channel]) / 2)
    np.testing.assert_allclose(un["T"] + un["Rf"], 1, atol=1e-12)
    np.testing.assert_allclose(un["T"] + un["Rb"], 1, atol=1e-12)
    assert np.max(abs(s["Rf"] - q["Rf"])) > .05


def test_roughness_matches_explicit_bruggeman_layer():
    layers = system()
    layers[1].parameters["roughness_nm"]["value"] = 20
    p, m = make_parameters(layers)
    w = np.array([500., 600.])
    r = simulate(layers, p, m, w)
    air = elli.Cauchy(n0=1).get_mat()
    film = elli.Cauchy(n0=2).get_mat()
    mixed = elli.BruggemanEMA(film, air, .5)
    epsilon = mixed.get_tensor(w)[:, 0, 0]
    np.testing.assert_allclose(epsilon, (5 + np.sqrt(153)) / 8)
    manual = [Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True)),
              Layer("rough", ["Cauchy"], defaults(["Cauchy"], 20)),
              Layer("film", ["Cauchy"], defaults(["Cauchy"], 120))]
    manual[1].parameters["Cauchy.n0"]["value"] = np.sqrt(epsilon[0].real)
    manual[2].parameters["Cauchy.n0"]["value"] = 2
    q, qm = make_parameters(manual)
    for channel in r:
        np.testing.assert_allclose(r[channel], simulate(manual, q, qm, w)[channel], atol=1e-12)


def test_thickness_distribution_matches_independent_quadrature():
    layers = system()
    p, m = make_parameters(layers)
    w = np.array([470., 650.])
    sigma = 25.
    p[m[(1, "thickness_sigma_nm")]].value = sigma
    result = simulate(layers, p, m, w, angle=35, polarization="s")
    p[m[(1, "thickness_sigma_nm")]].value = 0

    def integrand(z):
        trial = p.copy()
        trial[m[(1, "thickness")]].value = 120 + sigma*z
        x = simulate(layers, trial, m, w, angle=35, polarization="s")
        return np.array([x["T"], x["Rf"], x["Rb"]]) * np.exp(-z*z/2) / np.sqrt(2*np.pi)

    expected, _ = quad_vec(integrand, -120/sigma, 9, epsabs=1e-8)
    expected /= ndtr(120/sigma)
    np.testing.assert_allclose(np.array(list(result.values())), expected, atol=2e-5)


def test_spectral_settings_and_roughness_participate_in_fit():
    layers = system()
    for layer in layers:
        for spec in layer.parameters.values():
            spec["vary"] = False
    film = layers[1]
    film.parameters["roughness_nm"]["value"] = 18
    p, m = make_parameters(layers)
    w = np.linspace(420, 800, 35)
    settings = {"T": {"angle": 35, "polarization": "p"},
                "Rf": {"angle": 60, "polarization": "s"}}
    spectra = {key: (w, simulate(layers, p, m, w, **setting)[key]) for key, setting in settings.items()}
    film.parameters["roughness_nm"].update(value=8, vary=True)
    result, m = fit(layers, spectra, settings=settings)
    assert result.params[m[(1, "roughness_nm")]].value == pytest.approx(18, abs=1e-3)


def test_thickness_sigma_participates_in_fit():
    layers = system()
    for layer in layers:
        for spec in layer.parameters.values():
            spec["vary"] = False
    film = layers[1]
    film.parameters["thickness_sigma_nm"]["value"] = 20
    p, m = make_parameters(layers)
    w = np.linspace(400, 800, 20)
    target = simulate(layers, p, m, w)["T"]
    film.parameters["thickness_sigma_nm"].update(value=10, vary=True)
    result, m = fit(layers, {"T": (w, target)})
    assert result.params[m[(1, "thickness_sigma_nm")]].value == pytest.approx(20, abs=0.01)
    film.parameters["thickness_sigma_nm"]["value"] = 0
    with pytest.raises(ValueError, match="初值必须大于 0"):
        fit(layers, {"T": (w, target)})


def test_reject_unsupported_geometries():
    layers = system()
    layers[0].parameters["Cauchy.k0"]["value"] = .01
    p, m = make_parameters(layers)
    with pytest.raises(ValueError, match="吸收基底"):
        simulate(layers, p, m, np.array([500.]), angle=30)
    layers[0].parameters["Cauchy.k0"]["value"] = 0
    layers.append(Layer("second", ["Cauchy"], defaults(["Cauchy"], 100)))
    layers[1].parameters["thickness_sigma_nm"]["vary"] = True
    layers[2].parameters["thickness_sigma_nm"]["value"] = 5
    with pytest.raises(ValueError, match="仅支持一层"):
        make_parameters(layers)


def test_old_material_import_defaults_sample_parameters():
    import json
    layers = system()
    p, m = make_parameters(layers)
    w = np.array([500., 600.])
    n = np.array([2., 2.])
    data = json.loads(material_json(layers[1], {k: p[m[(1, k)]].value for k in layers[1].parameters}, w, n, n*n))
    for key in ("roughness_nm", "thickness_sigma_nm"):
        del data["parameters"][key]
    loaded = load_material(json.dumps(data).encode())
    assert loaded.parameters["roughness_nm"]["value"] == 0
    assert loaded.parameters["thickness_sigma_nm"]["value"] == 0
