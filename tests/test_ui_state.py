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
    app.multiselect[1].set_value(["Tauc-Lorentz", "Gaussian"]).run()
    params = app.session_state["layer_values"][1]["parameters"]
    assert params["thickness"]["value"] == pytest.approx(150)
    assert params["eps_inf"]["value"] == pytest.approx(3.61)
    assert params["Tauc-Lorentz.A"]["value"] == pytest.approx(45)
    assert "Gaussian.A" in params
    app.multiselect[1].set_value(["Tauc-Lorentz"]).run()
    params = app.session_state["layer_values"][1]["parameters"]
    assert params["Tauc-Lorentz.A"]["value"] == pytest.approx(45)
    assert not app.exception
