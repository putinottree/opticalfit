import elli
import numpy as np
import pytest

from optifit.engine import (
    Layer, apply_scan_result, defaults, fit, make_parameters, optical_constants, simulate,
)
from optifit.material import load_material, material_json


def glass():
    return Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True))


def test_repeated_tauc_and_mixed_models_match_separate_pyelli_contributions():
    models = ["Tauc-Lorentz", "Tauc-Lorentz", "Gaussian"]
    film = Layer("WOx", models, defaults(models, 150))
    for key, value in {
        "Tauc-Lorentz.Eg": 1.5, "Tauc-Lorentz.E_minus_Eg": 2.0,
        "Tauc-Lorentz.A": 20, "Tauc-Lorentz.C_over_E": .3,
        "Tauc-Lorentz#2.Eg": 2.0, "Tauc-Lorentz#2.E_minus_Eg": 2.5,
        "Tauc-Lorentz#2.A": 10, "Tauc-Lorentz#2.C_over_E": .2,
    }.items():
        film.parameters[key]["value"] = value
    layers = [glass(), film]
    p, mapping = make_parameters(layers)
    w = np.linspace(350, 800, 41)
    _, epsilon = optical_constants(1, layers, p, mapping, w)
    expected = (1 + elli.TaucLorentz(Eg=1.5).add(A=20, E=3.5, C=1.05).get_dielectric(w)
                + elli.TaucLorentz(Eg=2).add(A=10, E=4.5, C=.9).get_dielectric(w)
                + elli.Gaussian().add(A=1, E=3, sigma=1).get_dielectric(w))
    np.testing.assert_allclose(epsilon, expected)
    perturbed = p.copy()
    perturbed[mapping[(1, "Tauc-Lorentz#2.A")]].value = 0
    _, changed = optical_constants(1, layers, perturbed, mapping, w)
    np.testing.assert_allclose(epsilon - changed, expected - 1
                               - elli.TaucLorentz(Eg=1.5).add(A=20, E=3.5, C=1.05).get_dielectric(w)
                               - elli.Gaussian().add(A=1, E=3, sigma=1).get_dielectric(w))
    assert np.max(np.abs(simulate(layers, p, mapping, w)["T"]
                         - simulate(layers, perturbed, mapping, w)["T"])) > 0.01


def test_fitting_independent_amplitudes():
    models = ["Gaussian", "Gaussian", "Lorentz energy"]
    film = Layer("film", models, defaults(models, 120))
    layers = [glass(), film]
    for layer in layers:
        for param in layer.parameters.values():
            param["vary"] = False
    for key, value in {"Gaussian.E": 2, "Gaussian.A": 2, "Gaussian#2.E": 3,
                       "Gaussian#2.A": 4, "Lorentz energy.A": 3}.items():
        film.parameters[key]["value"] = value
    p, m = make_parameters(layers)
    wavelengths = np.linspace(380, 800, 90)
    target = simulate(layers, p, m, wavelengths)
    for key, value in {"Gaussian.A": 1, "Gaussian#2.A": 1, "Lorentz energy.A": 1}.items():
        film.parameters[key].update(value=value, vary=True)
    result, m = fit(layers, {k: (wavelengths, v) for k, v in target.items()})
    for key, value in {"Gaussian.A": 2, "Gaussian#2.A": 4, "Lorentz energy.A": 3}.items():
        assert result.params[m[(1, key)]].value == pytest.approx(value, rel=1e-5)


def test_limits_and_composite_count():
    def layer(models):
        return Layer("layer", models, defaults(models, 100))
    make_parameters([layer(["Gaussian"] * 3), layer(["Gaussian"] * 6)])
    for layers in ([layer(["Gaussian"] * 4)], [glass(), layer(["Gaussian"] * 7)],
                   [layer(["Drude-Lorentz", "Drude-Lorentz"])],
                   [glass(), layer(["Tanguy"] * 4)]):
        with pytest.raises(ValueError, match="振子数"):
            make_parameters(layers)
    make_parameters([layer(["Drude-Lorentz", "Gaussian"]), layer(["Poles"] * 3)])


def test_repeated_material_roundtrip_and_scan_baselines():
    models = ["Cauchy", "Cauchy", "Gaussian", "Gaussian", "Tauc-Lorentz", "Tauc-Lorentz"]
    film = Layer("film", models, defaults(models, 150))
    film.parameters["Gaussian#2.A"]["value"] = 4
    scanned = apply_scan_result(film, {"n": 2., "thickness": 140.})
    assert scanned.parameters["Cauchy.n0"]["value"] == 1
    assert scanned.parameters["Cauchy#2.n0"]["value"] == 1
    assert scanned.parameters["Gaussian#2.A"]["value"] == 4
    layers = [glass(), scanned]
    p, m = make_parameters(layers)
    w = np.array([400., 600., 800.])
    n, eps = optical_constants(1, layers, p, m, w)
    data = material_json(scanned, {name: p[m[(1, name)]].value for name in scanned.parameters}, w, n, eps)
    restored = load_material(data.encode())
    assert restored.models == models
    assert restored.parameters["Gaussian#2.A"]["value"] == 4
    rp, rm = make_parameters([layers[0], restored])
    np.testing.assert_allclose(optical_constants(1, [layers[0], restored], rp, rm, w)[1], eps)
    assert all(not spec["vary"] for key, spec in restored.parameters.items() if key != "thickness")
    with pytest.raises(ValueError, match="振子数"):
        make_parameters([restored])


def test_legacy_material_with_distinct_models_remains_loadable():
    models = ["Cauchy", "Tauc-Lorentz"]
    layer = Layer("legacy", models, defaults(models, 100))
    w = np.array([500., 600.])
    p, m = make_parameters([glass(), layer])
    n, eps = optical_constants(1, [glass(), layer], p, m, w)
    data = material_json(layer, {key: p[m[(1, key)]].value for key in layer.parameters}, w, n, eps)
    assert load_material(data.encode()).models == models
