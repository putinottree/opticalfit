from io import BytesIO

import elli
import numpy as np
import pytest
from scipy.integrate import quad

from optifit.engine import Layer, apply_scan_result, defaults, fit, make_parameters, optical_constants, scan_thickness, simulate
from optifit.material import load_material, load_table, material_json


def system(model="Tauc-Lorentz"):
    glass = Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True))
    film = Layer("film", [model], defaults([model], 150))
    return [glass, film]


def fixed(layer):
    for spec in layer.parameters.values():
        spec["vary"] = False


def test_scan_and_followup_inherit_values():
    layers = system()
    fixed(layers[0])
    fixed(layers[1])
    layers[1].parameters["Tauc-Lorentz.A"]["value"] = 0
    layers[1].parameters["eps_inf"]["value"] = 1.9**2
    params, mapping = make_parameters(layers)
    w = np.linspace(400, 900, 100)
    target = simulate(layers, params, mapping, w)
    spectra = {k: (w, v) for k, v in target.items()}
    best, records = scan_thickness(layers, spectra, 1, 100, 200, 3, 1.8, 1.0, 3.0)
    assert len(records) == 3
    assert best["thickness"] == pytest.approx(150, abs=1e-4)
    assert best["n"] == pytest.approx(1.9, abs=1e-6)
    layers[1].parameters["eps_inf"]["value"] = best["n"]**2
    layers[1].parameters["thickness"]["value"] = best["thickness"]
    layers[1].parameters["Tauc-Lorentz.A"]["value"] = 5
    layers[1].parameters["Tauc-Lorentz.A"]["vary"] = True
    result, mapping = fit(layers, spectra)
    assert result.params[mapping[(1, "Tauc-Lorentz.A")]].value < 0.001
    assert result.params[mapping[(1, "thickness")]].value == pytest.approx(best["thickness"])
    assert result.params[mapping[(1, "eps_inf")]].value == pytest.approx(best["n"]**2)


@pytest.mark.parametrize("model", ["Cauchy", "Constant n", "Cauchy custom", "Cauchy Urbach", "Polynomial"])
def test_scan_transfer_does_not_duplicate_background(model):
    layers = system(model)
    if model == "Cauchy Urbach":
        layers[1].parameters["Cauchy Urbach.D"]["value"] = 0
    before = layers[1]
    after = apply_scan_result(before, {"n": 1.9, "thickness": 175})
    assert before.parameters["thickness"]["value"] == 150
    params, mapping = make_parameters([layers[0], after])
    index, _ = optical_constants(1, [layers[0], after], params, mapping, np.array([400., 600., 800.]))
    np.testing.assert_allclose(index, 1.9)
    assert params[mapping[(1, "thickness")]].value == 175


def test_scan_rejects_baseline_outside_bounds():
    layer = system("Cauchy")[1]
    layer.parameters["Cauchy.n0"]["min"] = 1.2
    with pytest.raises(ValueError, match="Cauchy.n0"):
        apply_scan_result(layer, {"n": 1.9, "thickness": 150})


def test_tauc_real_part_matches_kramers_kronig_integral():
    eg, e0, width, amplitude = 1.5, 3.5, 0.8, 25.0
    layers = system()
    layer = layers[1]
    for name, value in {"Eg": eg, "E_minus_Eg": e0-eg, "A": amplitude, "C_over_E": width/e0}.items():
        layer.parameters[f"Tauc-Lorentz.{name}"]["value"] = value
    p, mapping = make_parameters(layers)
    energies = np.array([1., 2., 3., 5.])
    wavelength = elli.conversion_wavelength_energy(energies)
    _, eps = optical_constants(1, layers, p, mapping, wavelength)

    def eps2(x):
        return amplitude * e0 * width * (x-eg)**2 / (((x*x-e0*e0)**2 + width*width*x*x) * x)

    for energy, calculated in zip(energies, eps):
        if energy > eg:
            integral = quad(lambda x: x * eps2(x) / (x + energy), eg, 1000,
                            weight="cauchy", wvar=energy)[0]
        else:
            integral = quad(lambda x: x * eps2(x) / (x*x - energy*energy), eg, 1000)[0]
        tail = quad(lambda x: x * eps2(x) / (x*x - energy*energy), 1000, np.inf)[0]
        assert calculated.real - layer.parameters["eps_inf"]["value"] == pytest.approx(2*(integral+tail)/np.pi, abs=1e-8)


def test_tauc_parameters_recover_with_absorbing_data():
    layers = system()
    for layer in layers:
        fixed(layer)
    film = layers[1]
    for name, value in {"Eg": 2.1, "E_minus_Eg": 1.4, "A": 50, "C_over_E": .45}.items():
        film.parameters[f"Tauc-Lorentz.{name}"]["value"] = value
    p, m = make_parameters(layers)
    w = np.linspace(350, 800, 80)
    target = simulate(layers, p, m, w)
    for name, value in {"Eg": 1.9, "E_minus_Eg": 1.6, "A": 40, "C_over_E": .55}.items():
        film.parameters[f"Tauc-Lorentz.{name}"].update(value=value, vary=True)
    result, m = fit(layers, {k: (w, v) for k, v in target.items()})
    for name, value in {"Eg": 2.1, "E_minus_Eg": 1.4, "A": 50, "C_over_E": .45}.items():
        assert result.params[m[(1, f"Tauc-Lorentz.{name}")]].value == pytest.approx(value, rel=1e-5)


@pytest.mark.parametrize(("model", "upstream", "offset"), [
    ("Constant n", lambda: elli.ConstantRefractiveIndex(n=1.5), 1),
    ("Cauchy custom", lambda: elli.CauchyCustomExponent(n0=1.5).add(f=0, e=-2), 1),
    ("Cauchy Urbach", lambda: elli.CauchyUrbach(n0=1.5, B=0, C=0, D=.01, Eg=2, Eu=.5), 1),
    ("Gaussian", lambda: elli.Gaussian().add(A=1, E=3, sigma=1), 0),
    ("Lorentz energy", lambda: elli.LorentzEnergy().add(A=5, E=3, gamma=.5), 1),
    ("Lorentz wavelength", lambda: elli.LorentzLambda().add(A=1, lambda_r=300, gamma=100), 1),
    ("Poles", lambda: elli.Poles(A_ir=.1, A_uv=1, E_uv=6), 0),
    ("Polynomial", lambda: elli.Polynomial(e0=1).add(f=0, e=1), 0),
    ("Sellmeier custom", lambda: elli.SellmeierCustomExponent().add(A=.1, e_A=2, B=.01, e_B=1), 0),
    ("Drude energy (pyElli)", lambda: elli.DrudeEnergy(A=1, gamma=.1), 0),
    ("Drude resistivity (pyElli)", lambda: elli.DrudeResistivity(rho_opt=.001, tau=10e-15), 0),
    ("Tanguy", lambda: elli.Tanguy(A=1, d=3, gamma=.1, R=.1, Eg=2, a=0, b=100), 1),
])
def test_added_models_match_pyelli(model, upstream, offset):
    layers = system(model)
    p, m = make_parameters(layers)
    w = np.array([400., 600., 800.])
    _, epsilon = optical_constants(1, layers, p, m, w)
    np.testing.assert_allclose(epsilon, 1 + upstream().get_dielectric(w) - offset)


def test_material_roundtrip_and_thickness_only_fit():
    layers = system()
    fixed(layers[0])
    p, m = make_parameters(layers)
    w = np.linspace(400, 800, 41)
    index, eps = optical_constants(1, layers, p, m, w)
    values = {name: p[m[(1, name)]].value for name in layers[1].parameters}
    encoded = material_json(layers[1], values, w, index, eps)
    imported = load_material(encoded.encode())
    assert imported.parameters["thickness"]["vary"]
    assert all(not spec["vary"] for name, spec in imported.parameters.items() if name != "thickness")
    target = simulate(layers, p, m, w)
    imported.parameters["thickness"]["value"] = 130
    result, m = fit([layers[0], imported], {k: (w, v) for k, v in target.items()})
    assert result.params[m[(1, "thickness")]].value == pytest.approx(150, abs=1e-4)


def test_table_material_interpolation_and_range():
    table = load_table(BytesIO(b"wavelength_nm,n,k\n800,2,0.2\n400,1.5,0.1\n"))
    layers = system("Tabulated n,k")
    layers[1].table = table
    p, m = make_parameters(layers)
    index, eps = optical_constants(1, layers, p, m, np.array([400., 600., 800.]))
    np.testing.assert_allclose(index, [1.5 + .1j, 1.75 + .15j, 2 + .2j])
    np.testing.assert_allclose(eps, index**2)
    with pytest.raises(ValueError):
        optical_constants(1, layers, p, m, np.array([300.]))
    with pytest.raises(ValueError):
        load_table(BytesIO(b"wavelength_nm,n,k\n400,1.5,0\n400,2,0\n"))
    eps_table = load_table(BytesIO(b"wavelength_nm,eps1,eps2\n400,2.24,0.3\n800,3.96,0.8\n"))
    np.testing.assert_allclose(eps_table["n"], [1.5, 2])
    np.testing.assert_allclose(eps_table["k"], [0.1, 0.2])
    encoded = material_json(layers[1],
                            {name: p[m[(1, name)]].value for name in layers[1].parameters},
                            np.array([400., 600., 800.]), index, eps)
    restored = load_material(encoded.encode())
    assert restored.table == table
    with pytest.raises(ValueError):
        load_table(BytesIO(b"wavelength_nm,eps1,eps2\n400,2,-1\n800,2,0\n"))
