import subprocess
import sys
from pathlib import Path
from zipfile import ZipFile

import elli
import numpy as np
import pytest
from scipy.constants import c, e, epsilon_0, h, hbar

from optifit.dispersions.extended_drude import ExtendedDrude
from optifit.engine import Layer, defaults, fit, make_parameters, optical_constants, simulate
from optifit.material import load_material, material_json
from optifit.transport import estimate_transport


MODEL = "Extended Drude (EDR)"


def system(models=None):
    models = models or [MODEL]
    return [Layer("glass", ["Cauchy"], defaults(["Cauchy"], 1, True)),
            Layer("film", models, defaults(models, 120))]


def test_image_formula_transition_and_pyelli_material():
    factor = h * c * 100 / e
    model = ExtendedDrude(plasma_eV=16000 * factor, gamma_low_eV=500 * factor,
                          gamma_high_eV=3500 * factor, crossover_eV=8000 * factor, width_eV=2000 * factor)
    wave = np.array([1000., 8000., 20000.])
    wavelength = 1e7 / wave
    expected_gamma = 500 - (500 - 3500) / np.pi * (np.arctan((wave - 8000) / 2000) + np.pi / 2)
    expected = -16000**2 / (wave**2 + 1j * wave * expected_gamma)
    np.testing.assert_allclose(model.damping(wave * factor), expected_gamma * factor)
    np.testing.assert_allclose(model.get_dielectric(wavelength), expected)
    assert model.damping(8000 * factor) == pytest.approx((500 + 3500) / 2 * factor)
    assert np.all(expected.imag > 0)
    medium = (model + 4).get_mat()
    result = elli.Structure(elli.AIR, [elli.Layer(medium, 100)], elli.AIR).evaluate(wavelength, 0)
    assert np.isfinite(result.R).all()


def test_constant_damping_matches_physical_drude():
    wavelength = np.array([10000., 2000., 500.])
    model = ExtendedDrude(plasma_eV=1.5, gamma_low_eV=0.1, gamma_high_eV=0.1)
    drude = elli.LorentzEnergy().add(A=1.5**2, E=0, gamma=0.1)
    np.testing.assert_allclose(model.get_dielectric(wavelength),
                               drude.get_dielectric(wavelength) - 1)


def test_dc_uses_actual_zero_frequency_damping_and_si_conversion():
    layers = system()
    film = layers[1]
    values = {"plasma_eV": 1.5, "gamma_low_eV": 0.1, "gamma_high_eV": 0.7,
              "crossover_eV": 0.2, "width_eV": 0.4}
    for key, value in values.items():
        film.parameters[f"{MODEL}.{key}"]["value"] = value
    p, mapping = make_parameters(layers)
    estimate = estimate_transport(film, 1, p, mapping)
    gamma_zero = 0.1 + 0.6 * (np.arctan(-0.5) + np.pi / 2) / np.pi
    assert gamma_zero != pytest.approx(0.1)
    sigma = epsilon_0 * e / hbar * 1.5**2 / gamma_zero
    assert estimate.conductivity == pytest.approx(sigma)
    assert estimate.sheet_resistance == pytest.approx(1 / (sigma * 120e-9))
    assert estimate.total_available
    assert "Γ(0)" in estimate.detail and "KK" in estimate.detail
    model = ExtendedDrude(**values)
    energy = 1e-9
    optical_sigma = epsilon_0 * e / hbar * energy * model.get_dielectric([h * c / (energy * e) * 1e9])[0].imag
    assert optical_sigma == pytest.approx(sigma, rel=1e-8)


def test_mixed_and_repeated_edr_dc_contributions_and_roundtrip():
    layers = system([MODEL, MODEL, "Drude"])
    layers[1].parameters[f"{MODEL}#2.plasma_eV"]["value"] = 0.75
    params, mapping = make_parameters(layers)
    estimate = estimate_transport(layers[1], 1, params, mapping)
    model = ExtendedDrude()
    expected = model.dc_conductivity() * 1.25 + epsilon_0 * e / hbar / .1
    assert estimate.conductivity == pytest.approx(expected)
    w = np.array([400., 600., 800.])
    n, eps = optical_constants(1, layers, params, mapping, w)
    values = {name: params[mapping[(1, name)]].value for name in layers[1].parameters}
    restored = load_material(material_json(layers[1], values, w, n, eps).encode())
    rp, rm = make_parameters([layers[0], restored])
    np.testing.assert_allclose(optical_constants(1, [layers[0], restored], rp, rm, w)[1], eps)
    assert estimate_transport(restored, 1, rp, rm).conductivity == pytest.approx(expected)


def test_edr_with_unknown_dc_contribution_reports_only_carrier_component():
    layers = system([MODEL, "Cody-Lorentz"])
    p, mapping = make_parameters(layers)
    estimate = estimate_transport(layers[1], 1, p, mapping)
    assert estimate.conductivity == pytest.approx(ExtendedDrude().dc_conductivity())
    assert not estimate.total_available
    assert "不能视为总电导率或总方阻" in estimate.detail


def test_archived_pyelli_exports_same_edr_source(tmp_path):
    root = Path(__file__).resolve().parents[1]
    source = root / "optifit" / "dispersions" / "extended_drude.py"
    with ZipFile(root / "pyElli-0.23.1.zip") as archive:
        assert archive.read("pyElli-0.23.1/src/elli/dispersions/extended_drude.py") == source.read_bytes()
        for module in ("brendel_bormann", "fano", "critical_point", "gervais"):
            assert archive.read(f"pyElli-0.23.1/src/elli/dispersions/{module}.py") == (
                root / "optifit" / "dispersions" / f"{module}.py").read_bytes()
        archive.extractall(tmp_path)
    subprocess.run(
        [sys.executable, "-c",
         "import sys; sys.path.insert(0, sys.argv[1]); import elli; "
         "from elli.dispersions import ExtendedDrude, BrendelBormann, Fano, CriticalPoint, Gervais; "
         "assert elli.ExtendedDrude is ExtendedDrude; "
         "assert ExtendedDrude().get_dielectric([500])[0].imag > 0; "
         "assert all(getattr(elli, cls.__name__) is cls for cls in "
         "(BrendelBormann, Fano, CriticalPoint, Gervais)); "
         "assert elli.__file__.startswith(sys.argv[1])",
         str(tmp_path / "pyElli-0.23.1" / "src")],
        check=True, cwd=tmp_path,
    )


def test_edr_parameters_reach_fitting_and_simulation():
    layers = system()
    for layer in layers:
        for parameter in layer.parameters.values():
            parameter["vary"] = False
    film = layers[1]
    film.parameters["eps_inf"]["value"] = 4
    film.parameters[f"{MODEL}.plasma_eV"]["value"] = 2.2
    film.parameters[f"{MODEL}.gamma_high_eV"]["value"] = 0.6
    p, m = make_parameters(layers)
    wavelengths = np.linspace(600, 3500, 100)
    target = simulate(layers, p, m, wavelengths)
    for name in ExtendedDrude.single_params_template:
        changed = p.copy()
        changed[m[(1, f"{MODEL}.{name}")]].value *= 1.2
        assert np.max(np.abs(simulate(layers, changed, m, wavelengths)["T"] - target["T"])) > 1e-7
    film.parameters[f"{MODEL}.plasma_eV"].update(value=1.8, vary=True)
    film.parameters[f"{MODEL}.gamma_high_eV"].update(value=0.5, vary=True)
    result, m = fit(layers, {name: (wavelengths, y) for name, y in target.items()})
    assert result.params[m[(1, f"{MODEL}.plasma_eV")]].value == pytest.approx(2.2, rel=1e-5)
    assert result.params[m[(1, f"{MODEL}.gamma_high_eV")]].value == pytest.approx(0.6, rel=1e-5)


@pytest.mark.parametrize("kwargs", [
    {"plasma_eV": -1}, {"gamma_low_eV": 0}, {"gamma_high_eV": -1},
    {"width_eV": 0}, {"crossover_eV": -1}, {"width_eV": float("nan")},
])
def test_invalid_parameters_raise(kwargs):
    with pytest.raises(ValueError):
        ExtendedDrude(**kwargs).get_dielectric([500])


def test_zero_plasma_and_zero_crossover():
    model = ExtendedDrude(plasma_eV=0, gamma_low_eV=0.1, gamma_high_eV=0.3, crossover_eV=0)
    assert model.damping(0) == pytest.approx(0.2)
    assert model.dc_conductivity() == 0
    np.testing.assert_array_equal(model.get_dielectric([400, 800]), [0, 0])
    with pytest.raises(ValueError):
        model.get_dielectric([0])
