import hashlib
import json

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from optifit.data import read_spectrum
from optifit.engine import MODELS, Layer, defaults, fit, make_parameters, optical_constants, simulate


st.set_page_config(page_title="OptiFit Studio", layout="wide")
st.title("OptiFit Studio")
st.caption("pyElli · 多层薄膜 · 正入射透射及双向反射光谱反演")

with st.sidebar:
    st.header("结构")
    layer_count = st.number_input("薄膜层数", min_value=0, max_value=100, value=1, step=1)
    st.caption("从入射空气侧到基底侧依次排列薄膜；背面为空气。")
    st.header("光谱文件单位")
    wavelength_unit = st.selectbox("波长单位", ["nm", "µm"])
    signal_unit = st.selectbox("光谱值单位", ["fraction", "%"])
    st.caption("fraction 为 0–1；% 为 0–100。每个文件必须使用相同单位。")

layers = []
for index in range(layer_count + 1):
    substrate = index == 0
    title = "基底 · thick film (mm)" if substrate else f"薄膜 {index} · thin film (nm)"
    with st.expander(title, expanded=index <= 1):
        name = st.text_input("材料名称", value="基底" if substrate else f"薄膜 {index}", key=f"name_{index}")
        models = st.multiselect("Models · 材料类型 all", MODELS, default=["Cauchy"], key=f"models_{index}")
        if not models:
            st.warning("请选择至少一个模型。")
        else:
            initial = defaults(models, 1.0 if substrate else 100.0, substrate)
            table = pd.DataFrame.from_dict(initial, orient="index")
            table.index.name = "参数"
            edited = st.data_editor(
                table, key=f"parameters_{index}_{'_'.join(models)}",
                column_config={
                    "value": st.column_config.NumberColumn("初值"),
                    "min": st.column_config.NumberColumn("下限"),
                    "max": st.column_config.NumberColumn("上限"),
                    "vary": st.column_config.CheckboxColumn("拟合"),
                },
                disabled=["参数"], use_container_width=True,
            )
            layers.append(Layer(name, list(models), edited.to_dict(orient="index")))

st.header("测量光谱")
columns = st.columns(3)
uploaded = {}
for col, channel, label in zip(columns, ["T", "Rf", "Rb"], ["透射 T", "正向反射 Rf（薄膜侧）", "反向反射 Rb（基底侧）"]):
    with col:
        uploaded[channel] = st.file_uploader(label, type=["csv", "txt", "dat"], key=f"upload_{channel}")
st.caption("两列：波长、强度；支持逗号、分号或空白分隔，可带一行文本表头。三条光谱的波长网格可以不同。")

spectra = {}
file_errors = []
for channel, file in uploaded.items():
    if file is not None:
        try:
            spectra[channel] = read_spectrum(file.getvalue(), wavelength_unit, signal_unit)
        except ValueError as exc:
            file_errors.append(f"{channel}: {exc}")
for error in file_errors:
    st.error(error)

if len(layers) != layer_count + 1 or file_errors:
    st.stop()

try:
    params, mapping = make_parameters(layers)
except (ValueError, TypeError, KeyError) as exc:
    st.error(f"参数错误: {exc}")
    st.stop()

signature = hashlib.sha256(json.dumps({
    "layers": [vars(layer) for layer in layers],
    "spectra": {channel: [x.tolist(), y.tolist()] for channel, (x, y) in spectra.items()},
}, sort_keys=True, ensure_ascii=False).encode()).hexdigest()

if st.button("开始联合拟合", type="primary"):
    try:
        with st.spinner("正在拟合，请稍候……"):
            result, mapping = fit(layers, spectra)
        st.session_state.fit_result = {
            "signature": signature,
            "values": {key: par.value for key, par in result.params.items()},
            "stderr": {key: par.stderr for key, par in result.params.items()},
            "message": str(result.message),
            "nfev": result.nfev,
            "rmse": float(np.sqrt(np.mean(result.residual ** 2))),
        }
    except (ValueError, FloatingPointError, OverflowError) as exc:
        st.session_state.pop("fit_result", None)
        st.error(f"拟合失败: {exc}")

saved = st.session_state.get("fit_result")
if saved and saved["signature"] == signature:
    for key, value in saved["values"].items():
        params[key].value = value
    st.success(f"拟合完成 · RMSE = {saved['rmse']:.6g} · 计算次数 {saved['nfev']} · {saved['message']}")
elif saved:
    st.info("输入已改变，之前的拟合结果不再使用。")
    saved = None

if spectra:
    wavelengths = np.unique(np.concatenate([wavelength for wavelength, _ in spectra.values()]))
else:
    st.info("未导入光谱：显示 400–1000 nm 的初始模拟。")
    wavelengths = np.linspace(400, 1000, 301)

try:
    calculated = simulate(layers, params, mapping, wavelengths)
    plot = go.Figure()
    colors = {"T": "#2a9d8f", "Rf": "#e76f51", "Rb": "#457b9d"}
    for channel in ["T", "Rf", "Rb"]:
        plot.add_scatter(x=wavelengths, y=calculated[channel], name=f"{channel} 模型",
                         line={"color": colors[channel]})
        if channel in spectra:
            x, y = spectra[channel]
            plot.add_scatter(x=x, y=y, name=f"{channel} 测量", mode="markers",
                             marker={"color": colors[channel], "size": 4})
    plot.update_layout(xaxis_title="波长 (nm)", yaxis_title="强度 (0–1)", hovermode="x unified")
    st.plotly_chart(plot, use_container_width=True)

    st.subheader("光学常数")
    selected = st.selectbox("查看材料", range(len(layers)), format_func=lambda i: f"{i}: {layers[i].name}")
    refractive_index, epsilon = optical_constants(selected, layers, params, mapping, wavelengths)
    constants = pd.DataFrame({"wavelength_nm": wavelengths, "n": refractive_index.real,
                              "k": refractive_index.imag, "eps1": epsilon.real, "eps2": epsilon.imag})
    fig = go.Figure()
    for column in ["n", "k", "eps1", "eps2"]:
        fig.add_scatter(x=wavelengths, y=constants[column], name=column)
    fig.update_layout(xaxis_title="波长 (nm)", hovermode="x unified")
    st.plotly_chart(fig, use_container_width=True)
    st.download_button("下载所选材料 n/k/eps1/eps2 CSV", constants.to_csv(index=False).encode(),
                       file_name="optical_constants.csv", mime="text/csv")

    rows = []
    for i, layer in enumerate(layers):
        for name, spec in layer.parameters.items():
            key = mapping[(i, name)]
            rows.append({"层": layer.name, "参数": name, "值": params[key].value,
                         "单位": ("mm" if i == 0 else "nm") if name == "thickness" else "",
                         "拟合": spec["vary"], "标准误差": saved["stderr"][key] if saved else None})
    st.subheader("参数与厚度")
    parameters_table = pd.DataFrame(rows)
    st.dataframe(parameters_table, use_container_width=True)
    st.download_button("下载参数 CSV", parameters_table.to_csv(index=False).encode("utf-8-sig"),
                       file_name="parameters.csv", mime="text/csv")
    output = pd.DataFrame({"wavelength_nm": wavelengths, **calculated})
    for channel, (x, y) in spectra.items():
        output[f"{channel}_measured"] = pd.Series(y, index=x).reindex(wavelengths).to_numpy()
    st.download_button("下载拟合光谱 CSV", output.to_csv(index=False).encode(),
                       file_name="spectra.csv", mime="text/csv")
except (ValueError, FloatingPointError, OverflowError) as exc:
    st.error(f"计算失败: {exc}")
