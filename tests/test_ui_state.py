from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from optifit.engine import Layer, defaults


def test_fitted_values_survive_adding_and_removing_a_model():
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    layer = Layer("WOx", ["Tauc-Lorentz"], defaults(["Tauc-Lorentz"], 150))
    layer.parameters["eps_inf"]["value"] = 3.61
    layer.parameters["Tauc-Lorentz.A"]["value"] = 45
    app.session_state["pending_layers"] = {1: layer}
    app.run()
    assert not app.exception
    app.number_input(key="model_count_1").set_value(2).run()
    app.selectbox(key="model_1_1").set_value("Gaussian").run()
    params = app.session_state["layer_values"][1]["parameters"]
    assert params["thickness"]["value"] == pytest.approx(150)
    assert params["eps_inf"]["value"] == pytest.approx(3.61)
    assert params["Tauc-Lorentz.A"]["value"] == pytest.approx(45)
    assert "Gaussian.A" in params
    app.number_input(key="model_count_1").set_value(1).run()
    params = app.session_state["layer_values"][1]["parameters"]
    assert params["Tauc-Lorentz.A"]["value"] == pytest.approx(45)
    assert not app.exception


def test_ui_add_duplicate_and_import_six_term_material():
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    layer = Layer("WOx", ["Tauc-Lorentz"] * 6, defaults(["Tauc-Lorentz"] * 6, 150))
    layer.parameters["Tauc-Lorentz#2.A"]["value"] = 33
    app.session_state["pending_layers"] = {1: layer}
    app.run()
    assert not app.exception
    assert app.number_input(key="model_count_1").value == 6
    assert all(app.selectbox(key=f"model_1_{i}").value == "Tauc-Lorentz" for i in range(6))
    assert app.session_state["layer_values"][1]["parameters"]["Tauc-Lorentz#2.A"]["value"] == 33
    app.selectbox(key="model_1_0").set_value("Gaussian").run()
    params = app.session_state["layer_values"][1]["parameters"]
    assert params["Tauc-Lorentz.A"]["value"] == 33
    assert params["Gaussian.A"]["value"] == 1
    assert not app.exception


def test_oblique_settings_are_independent():
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    app.number_input(key="angle_T").set_value(45.0).run()
    app.selectbox(key="polarization_T").set_value("p").run()
    app.number_input(key="angle_Rf").set_value(60.0).run()
    app.selectbox(key="polarization_Rf").set_value("s").run()
    assert app.number_input(key="angle_T").value == 45.0
    assert app.selectbox(key="polarization_T").value == "p"
    assert app.number_input(key="angle_Rf").value == 60.0
    assert app.selectbox(key="polarization_Rf").value == "s"
    assert app.number_input(key="angle_Rb").value == 0
    assert not app.exception
    assert not app.error
