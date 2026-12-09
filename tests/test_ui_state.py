from pathlib import Path

import numpy as np
import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from optifit.engine import Layer, defaults, make_parameters, simulate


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


def test_six_colors_and_differences_follow_fit_and_channel_settings(monkeypatch):
    class Upload:
        def __init__(self, x, y):
            self.content = "\n".join(f"{a},{b}" for a, b in zip(x, y)).encode()

        def getvalue(self):
            return self.content

    x = np.arange(380.0, 781.0, 10.0)
    layers = [Layer("基底", ["Cauchy"], defaults(["Cauchy"], 1.0, True)),
              Layer("薄膜 1", ["Cauchy"], defaults(["Cauchy"], 100))]
    params, mapping = make_parameters(layers)
    uploads = {}
    for channel, angle in (("T", 0), ("Rf", 30), ("Rb", 0)):
        y = simulate(layers, params, mapping, x, angle=angle)[channel]
        uploads[f"upload_{channel}"] = Upload(x, y)
    file_uploader = st.file_uploader
    monkeypatch.setattr(st, "file_uploader", lambda *args, **kwargs: uploads.get(kwargs["key"])
                        if kwargs.get("key") in uploads else file_uploader(*args, **kwargs))

    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=60).run()
    app.number_input(key="angle_Rf").set_value(30.0).run()
    color_table = next(frame.value for frame in app.dataframe if "sRGB" in frame.value.columns)
    assert len(color_table) == 6
    assert set(color_table["类型"]) == {"测量", "当前模型（初值）"}
    assert not app.exception

    next(button for button in app.button if button.label == "开始联合拟合").click().run(timeout=60)
    assert not app.exception
    assert not app.error
    color_table = next(frame.value for frame in app.dataframe if "sRGB" in frame.value.columns)
    difference_table = next(frame.value for frame in app.dataframe if "ΔE00" in frame.value.columns)
    assert len(color_table) == 6
    assert set(color_table["类型"]) == {"测量", "拟合"}
    assert set(difference_table["光谱"]) == {"T", "Rf", "Rb"}
    assert difference_table["ΔE00"].max() < 1e-6


def test_incomplete_measurement_does_not_hide_model_colors(monkeypatch):
    class Upload:
        def getvalue(self):
            return b"400,0.5\n780,0.5\n"

    file_uploader = st.file_uploader
    monkeypatch.setattr(st, "file_uploader", lambda *args, **kwargs: Upload()
                        if kwargs.get("key") == "upload_T" else file_uploader(*args, **kwargs))
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    assert not app.exception
    assert any("完整覆盖" in warning.value for warning in app.warning)
    color_table = next(frame.value for frame in app.dataframe if "sRGB" in frame.value.columns)
    assert len(color_table) == 3
    assert set(color_table["类型"]) == {"当前模型（初值）"}


def test_model_color_failure_preserves_measured_color(monkeypatch):
    class Upload:
        def getvalue(self):
            return "\n".join(f"{x},0.5" for x in range(380, 781, 10)).encode()

    import optifit.engine as engine
    file_uploader = st.file_uploader
    monkeypatch.setattr(st, "file_uploader", lambda *args, **kwargs: Upload()
                        if kwargs.get("key") == "upload_T" else file_uploader(*args, **kwargs))

    calls = 0

    def fail_visible(layers, params, mapping, wavelength, **settings):
        nonlocal calls
        calls += 1
        if len(wavelength) == 41 and calls > 1:
            raise ValueError("模型不覆盖可见波段")
        return simulate(layers, params, mapping, wavelength, **settings)

    monkeypatch.setattr(engine, "simulate", fail_visible)
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    assert not app.exception
    assert any("模型不覆盖可见波段" in warning.value for warning in app.warning)
    color_table = next(frame.value for frame in app.dataframe if "sRGB" in frame.value.columns)
    assert list(color_table[color_table["光谱"] == "T"]["类型"]) == ["测量"]
