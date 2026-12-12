from pathlib import Path

import numpy as np
import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from optifit.engine import Layer, defaults, make_parameters, simulate
from optifit.transport import estimate_transport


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


def test_transport_table_reports_each_film_and_unavailable_models():
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    next(widget for widget in app.number_input if widget.label == "薄膜层数").set_value(2).run()
    films = {1: Layer("导电膜", ["Drude"], defaults(["Drude"], 100)),
             2: Layer("介质膜", ["Tauc-Lorentz"], defaults(["Tauc-Lorentz"], 80))}
    app.session_state["pending_layers"] = films
    app.run()
    assert not app.exception
    table = next(frame.value for frame in app.dataframe if "薄膜主体总 σ₀ (S/m)" in frame.value.columns)
    assert list(table["薄膜"]) == ["1: 导电膜", "2: 介质膜"]
    assert float(table.iloc[0]["薄膜主体总 σ₀ (S/m)"]) > 0
    assert table.iloc[1]["薄膜主体总 σ₀ (S/m)"] == "不可计算"
    assert table.iloc[1]["薄膜主体总 R□ (Ω/□)"] == "不可计算"
    assert any("模型初值" in caption.value for caption in app.caption)


@pytest.mark.parametrize("model", ["Drude", "Extended Drude (EDR)"])
def test_transport_table_uses_fitted_thickness(monkeypatch, model):
    class Upload:
        def __init__(self, x, y):
            self.content = "\n".join(f"{a},{b}" for a, b in zip(x, y)).encode()

        def getvalue(self):
            return self.content

    substrate = Layer("基底", ["Cauchy"], defaults(["Cauchy"], 1.0, True))
    substrate.parameters["Cauchy.n0"]["vary"] = False
    film = Layer("薄膜 1", [model], defaults([model], 125))
    amplitude = "Drude.A" if model == "Drude" else "Extended Drude (EDR).plasma_eV"
    film.parameters[amplitude]["vary"] = False
    layers = [substrate, film]
    params, mapping = make_parameters(layers)
    x = np.linspace(400, 900, 80)
    target = Upload(x, simulate(layers, params, mapping, x)["T"])
    expected = estimate_transport(film, 1, params, mapping)
    film.parameters["thickness"]["value"] = 100

    file_uploader = st.file_uploader
    monkeypatch.setattr(st, "file_uploader", lambda *args, **kwargs: target
                        if kwargs.get("key") == "upload_T" else file_uploader(*args, **kwargs))
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=60).run()
    app.session_state["pending_layers"] = {0: substrate, 1: film}
    app.run()
    next(button for button in app.button if button.label == "开始联合拟合").click().run(timeout=60)
    assert not app.exception
    assert not app.error
    table = next(frame.value for frame in app.dataframe if "薄膜主体总 σ₀ (S/m)" in frame.value.columns)
    assert table.iloc[0]["厚度 d (nm)"] == pytest.approx(125, abs=1e-3)
    assert float(table.iloc[0]["薄膜主体总 R□ (Ω/□)"]) == pytest.approx(expected.sheet_resistance, rel=1e-5)
    assert any("当前拟合参数" in caption.value for caption in app.caption)


def test_edr_menu_and_transport_display():
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    app.selectbox(key="model_1_0").set_value("Extended Drude (EDR)").run()
    assert not app.exception
    assert not app.error
    table = next(frame.value for frame in app.dataframe if "薄膜主体总 σ₀ (S/m)" in frame.value.columns)
    assert float(table.iloc[0]["薄膜主体总 σ₀ (S/m)"]) > 0
    assert float(table.iloc[0]["薄膜主体总 R□ (Ω/□)"]) > 0
    assert "Γ(0)" in table.iloc[0]["说明"]
    assert "KK" in table.iloc[0]["说明"]
    assert any("gamma_low" in caption.value and "eV" in caption.value for caption in app.caption)


@pytest.mark.parametrize("model", ["Brendel-Bormann", "Fano", "Critical Point", "Gervais"])
def test_new_model_in_menu_and_transport(model):
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=30).run()
    app.selectbox(key="model_1_0").set_value(model).run()
    assert not app.exception
    assert not app.error
    table = next(frame.value for frame in app.dataframe if "薄膜主体总 σ₀ (S/m)" in frame.value.columns)
    assert table.iloc[0]["薄膜主体总 σ₀ (S/m)"] == "不可计算"
    assert table.iloc[0]["薄膜主体总 R□ (Ω/□)"] == "不可计算"
    app.number_input(key="model_count_1").set_value(2).run()
    app.selectbox(key="model_1_1").set_value("Drude").run()
    assert not app.exception
    assert not app.error
    table = next(frame.value for frame in app.dataframe if "薄膜主体总 σ₀ (S/m)" in frame.value.columns)
    assert float(table.iloc[0]["薄膜主体总 σ₀ (S/m)"]) > 0
