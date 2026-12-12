import hashlib
import json
from copy import deepcopy

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from optifit.colorimetry import VISIBLE_NM, compare_colors, spectral_color, visible_wavelengths
from optifit.data import read_spectrum
from optifit.engine import MODELS, Layer, apply_scan_result, carry_parameters, defaults, fit, make_parameters, optical_constants, oscillator_count, scan_thickness, simulate
from optifit.material import load_material, load_table, material_json
from optifit.transport import estimate_transport


st.set_page_config(page_title="OptiFit Studio", layout="wide")
st.title("OptiFit Studio")
st.caption("pyElli · 多层薄膜 · 透射及双向反射光谱反演")

with st.sidebar:
    st.header("结构")
    layer_count = st.number_input("薄膜层数", min_value=0, max_value=100, value=1, step=1)
    st.caption("从入射空气侧到基底侧依次排列薄膜；背面为空气。")
    st.header("光谱文件单位")
    wavelength_unit = st.selectbox("波长单位", ["nm", "µm"])
    signal_unit = st.selectbox("光谱值单位", ["fraction", "%"])
    st.caption("fraction 为 0–1；% 为 0–100。每个文件必须使用相同单位。")

if "layer_values" not in st.session_state:
    st.session_state.layer_values = {}
if "editor_revisions" not in st.session_state:
    st.session_state.editor_revisions = {}


def set_layer(index, layer):
    st.session_state.layer_values[index] = {
        "parameters": layer.parameters, "table": layer.table, "models": layer.models,
    }
    st.session_state[f"name_{index}"] = layer.name
    st.session_state[f"model_count_{index}"] = len(layer.models)
    for position, model in enumerate(layer.models):
        st.session_state[f"model_{index}_{position}"] = model
    st.session_state.editor_revisions[index] = st.session_state.editor_revisions.get(index, 0) + 1


pending = st.session_state.pop("pending_layers", {})
for index, layer in pending.items():
    set_layer(index, layer)

layers = []
for index in range(layer_count + 1):
    substrate = index == 0
    title = "基底 · thick film (mm)" if substrate else f"薄膜 {index} · thin film (nm)"
    with st.expander(title, expanded=index <= 1):
        uploaded_material = st.file_uploader("导入 OptiFit 材料 JSON", type=["json"], key=f"material_{index}")
        if st.button("应用导入材料", key=f"import_{index}"):
            try:
                if uploaded_material is None:
                    raise ValueError("请先选择材料 JSON。")
                imported = load_material(uploaded_material.getvalue())
                limit = 3 if substrate else 6
                if oscillator_count(imported.models) > limit:
                    raise ValueError(f"该层最多支持 {limit} 个振子；Drude-Lorentz、Poles、Tanguy 计为 2。")
                # Thickness is sample-specific; retain the current layer's thickness settings.
                prior = st.session_state.layer_values.get(index, {}).get("parameters", {})
                for param in ("thickness", "roughness_nm", "thickness_sigma_nm"):
                    if param in prior:
                        imported.parameters[param] = prior[param].copy()
                st.session_state.pending_layers = {index: imported}
                st.session_state.pop("fit_result", None)
                st.rerun()
            except ValueError as exc:
                st.error(f"导入失败: {exc}")
        name = st.text_input("材料名称", value="基底" if substrate else f"薄膜 {index}", key=f"name_{index}")
        model_count = st.number_input("模型槽位数", min_value=1, max_value=3 if substrate else 6,
                                      value=1, step=1, key=f"model_count_{index}")
        models = []
        prior_models = st.session_state.layer_values.get(index, {}).get("models", ["Cauchy"])
        for position in range(model_count):
            default_model = prior_models[position] if position < len(prior_models) else "Tauc-Lorentz"
            models.append(st.selectbox(f"槽位 {position + 1} · Models", MODELS,
                                       index=MODELS.index(default_model), key=f"model_{index}_{position}"))
        count = oscillator_count(models)
        limit = 3 if substrate else 6
        st.caption(f"当前模型项计数：{count} / {limit}。每个槽位独立；复合模型 Drude-Lorentz、Poles、Tanguy 计 2。表格材料只可单独使用。")
        if "Extended Drude (EDR)" in models:
            st.caption("EDR 五个参数均为 eV：plasma_eV 为等离子体能量（不是其平方），gamma_low/high 为两端阻尼能量，"
                       "crossover 为过渡中心，width 为过渡宽度。图片公式直接代入变阻尼，不保证 KK 因果一致性。")
        if "Critical Point" in models:
            st.caption("Critical Point 的 dimension 为固定整数 0–3（分别对应 0D–3D），不能勾选拟合；phase_rad 为弧度，bandwidth_eV 用于 2D/3D。")
        if "Gervais" in models:
            st.caption("Gervais：LO=TO+LO_minus_TO；同层 Gervais 因子相乘并乘 ε∞，其他模型另加。独立 LO/TO 阻尼不保证总响应被动。")
        if "Fano" in models:
            st.caption("Fano 为因果复介电线型，q 无量纲；其单项可能有负吸收，需要合适的连续背景并检查总介电函数。")
        if count > limit:
            st.error(f"超过本层振子数量上限 {limit}；请减少槽位或改用单振子模型。")
        if not models:
            st.warning("请选择至少一个模型。")
        else:
            prior = st.session_state.layer_values.get(index, {})
            if prior and prior.get("models") != list(models):
                st.session_state.editor_revisions[index] = st.session_state.editor_revisions.get(index, 0) + 1
            initial = carry_parameters(prior, models, 1.0 if substrate else 100.0, substrate)
            table_data = prior.get("table")
            if "Tabulated n,k" in models:
                table_file = st.file_uploader("导入 wavelength_nm,n,k 或 wavelength_nm,eps1,eps2 CSV", type=["csv"], key=f"nk_table_{index}_{st.session_state.editor_revisions.get(index, 0)}")
                if table_file:
                    try:
                        table_data = load_table(table_file)
                    except ValueError as exc:
                        st.error(str(exc))
                        st.stop()
                if table_data is None:
                    st.warning("请导入 n,k 表格 CSV，或导入包含表格的材料 JSON。")
                    st.stop()
                initial["eps_inf"].update(value=1.0, vary=False)
            table = pd.DataFrame.from_dict(initial, orient="index")
            table.index.name = "参数"
            edited = st.data_editor(
                table, key=f"parameters_{index}_{'_'.join(models)}_{st.session_state.editor_revisions.get(index, 0)}",
                column_config={
                    "value": st.column_config.NumberColumn("初值"),
                    "min": st.column_config.NumberColumn("下限"),
                    "max": st.column_config.NumberColumn("上限"),
                    "vary": st.column_config.CheckboxColumn("拟合"),
                },
                disabled=["参数"], use_container_width=True,
            )
            layer = Layer(name, list(models), edited.to_dict(orient="index"), table_data if "Tabulated n,k" in models else None)
            st.session_state.layer_values[index] = {"parameters": layer.parameters, "table": layer.table, "models": layer.models}
            layers.append(layer)

st.header("测量光谱")
columns = st.columns(3)
uploaded = {}
for col, channel, label in zip(columns, ["T", "Rf", "Rb"], ["透射 T", "正向反射 Rf（薄膜侧）", "反向反射 Rb（基底侧）"]):
    with col:
        uploaded[channel] = st.file_uploader(label, type=["csv", "txt", "dat"], key=f"upload_{channel}")
st.caption("两列：波长、强度；支持逗号、分号或空白分隔，可带一行文本表头。三条光谱的波长网格可以不同。")
st.caption("角度从各自入射空气侧测量。斜入射仅支持透明基底；粗糙层及厚度分布在薄膜参数表中设置，默认关闭。")

spectra = {}
settings = {}
file_errors = []
for channel, file in uploaded.items():
    with columns[["T", "Rf", "Rb"].index(channel)]:
        angle = st.number_input(f"{channel} 入射角 (度)", min_value=0.0, max_value=89.9,
                                value=0.0, key=f"angle_{channel}")
        polarization = st.selectbox(f"{channel} 偏振", ["unpolarized", "s", "p"],
                                    format_func=lambda p: {"unpolarized": "非偏振", "s": "s 偏振", "p": "p 偏振"}[p],
                                    key=f"polarization_{channel}")
        settings[channel] = {"angle": angle, "polarization": polarization}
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

def input_signature(input_layers, input_spectra):
    return hashlib.sha256(json.dumps({
        "layers": [vars(layer) for layer in input_layers],
        "spectra": {channel: [x.tolist(), y.tolist()] for channel, (x, y) in input_spectra.items()},
        "settings": settings,
    }, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


signature = input_signature(layers, spectra)

st.header("分阶段拟合")
if layer_count:
    scan_layer = st.selectbox("扫描的薄膜", range(1, len(layers)), format_func=lambda i: f"{i}: {layers[i].name}")
    scan_cols = st.columns(5)
    with scan_cols[0]:
        scan_min = st.number_input("扫描起点 (nm)", min_value=0.000001, value=50.0)
    with scan_cols[1]:
        scan_max = st.number_input("扫描终点 (nm)", min_value=0.000001, value=500.0)
    with scan_cols[2]:
        scan_count = st.number_input("扫描初值数", min_value=2, max_value=100, value=10)
    with scan_cols[3]:
        scan_n = st.number_input("n 初值", min_value=0.01, max_value=10.0, value=1.8)
    with scan_cols[4]:
        scan_n_range = st.slider("n 拟合范围", min_value=0.01, max_value=10.0, value=(1.0, 4.0))
    st.caption("每个厚度初值分别拟合选定层的透明常数 n 和厚度（背景 ε=n²）；其他层全部固定。最佳结果写入厚度及 eps_inf。为避免背景重复，折射率模型常数项重置为 1，Polynomial.e0 重置为 0；其他参数保留。")
    if st.button("第一阶段：扫描厚度并拟合 n"):
        try:
            if layers[scan_layer].models == ["Tabulated n,k"]:
                raise ValueError("表格材料不能接收 n² 背景；请先选择振子模型。")
            with st.spinner("扫描并拟合中……"):
                best, records = scan_thickness(layers, spectra, scan_layer, scan_min, scan_max,
                                               scan_count, scan_n, *scan_n_range, settings=settings)
            updated = apply_scan_result(layers[scan_layer], best)
            stage_one = deepcopy(layers)
            stage_one[scan_layer].models = ["Cauchy"]
            stage_one[scan_layer].table = None
            stage_one[scan_layer].parameters = defaults(["Cauchy"], best["thickness"])
            stage_one[scan_layer].parameters["thickness"] = {**updated.parameters["thickness"], "value": best["thickness"]}
            stage_one[scan_layer].parameters["Cauchy.n0"]["value"] = best["n"]
            stage_params, stage_mapping = make_parameters(stage_one)
            stage_curves = {
                channel: (x, y, simulate(stage_one, stage_params, stage_mapping, x, **settings[channel])[channel])
                for channel, (x, y) in spectra.items()
            }
            st.session_state.scan_result = {"best": best, "records": records, "layer": updated.name,
                                            "curves": stage_curves}
            st.session_state.pending_layers = {scan_layer: updated}
            st.session_state.pop("fit_result", None)
            st.rerun()
        except (ValueError, FloatingPointError, OverflowError) as exc:
            st.error(f"扫描失败: {exc}")
    if st.session_state.get("scan_result"):
        scan_result = st.session_state.scan_result
        st.info(f"历史扫描 {scan_result['layer']}: n={scan_result['best']['n']:.6g}, d={scan_result['best']['thickness']:.6g} nm, RMSE={scan_result['best']['rmse']:.6g}；结果已写入初值。")
        with st.expander("查看扫描记录"):
            st.dataframe(pd.DataFrame(scan_result["records"]), use_container_width=True)
            stage_plot = go.Figure()
            for channel, (x, measured, predicted) in scan_result["curves"].items():
                stage_plot.add_scatter(x=x, y=measured, name=f"{channel} 测量", mode="markers")
                stage_plot.add_scatter(x=x, y=predicted, name=f"{channel} 第一阶段")
            stage_plot.update_layout(xaxis_title="波长 (nm)", yaxis_title="强度 (0–1)")
            st.plotly_chart(stage_plot, use_container_width=True)
    st.caption("第二阶段使用表格中的初值拟合选定振子；加入振子后其非零贡献可能使折射率与第一阶段有所变化。成功拟合自动写回初值，可继续添加模型。")

if st.button("开始联合拟合", type="primary"):
    try:
        fit_layers = deepcopy(layers)
        previous = st.session_state.get("fit_result")
        if previous and previous["signature"] == signature:
            for i, layer in enumerate(fit_layers):
                for name in layer.parameters:
                    layer.parameters[name]["value"] = previous["values"][mapping[(i, name)]]
        with st.spinner("正在拟合，请稍候……"):
            result, mapping = fit(fit_layers, spectra, settings=settings)
        for i, layer in enumerate(fit_layers):
            for name in layer.parameters:
                layer.parameters[name]["value"] = result.params[mapping[(i, name)]].value
        st.session_state.fit_result = {
            "signature": input_signature(fit_layers, spectra),
            "values": {key: par.value for key, par in result.params.items()},
            "stderr": {key: par.stderr for key, par in result.params.items()},
            "message": str(result.message),
            "nfev": result.nfev,
            "rmse": float(np.sqrt(np.mean(result.residual ** 2))),
        }
        st.session_state.pending_layers = dict(enumerate(fit_layers))
        st.rerun()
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
    lower, upper = 400.0, 1000.0
    for layer in layers:
        if layer.table:
            lower = max(lower, layer.table["wavelength_nm"][0])
            upper = min(upper, layer.table["wavelength_nm"][-1])
    if lower >= upper:
        st.error("表格材料与默认 400–1000 nm 区间无重叠；请导入范围内的测量光谱。")
        st.stop()
    wavelengths = np.linspace(lower, upper, 301)

try:
    calculated = {}
    cache = {}
    for channel in ("T", "Rf", "Rb"):
        setting = settings[channel]
        key = (setting["angle"], setting["polarization"])
        if key not in cache:
            cache[key] = simulate(layers, params, mapping, wavelengths, **setting)
        calculated[channel] = cache[key][channel]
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
    values = {name: params[mapping[(selected, name)]].value for name in layers[selected].parameters}
    material_content = material_json(layers[selected], values, wavelengths, refractive_index, epsilon)
    st.download_button("保存所选材料（模型与光学常数 JSON）", material_content.encode("utf-8"),
                       file_name="optifit_material.json", mime="application/json")

    rows = []
    for i, layer in enumerate(layers):
        for name, spec in layer.parameters.items():
            key = mapping[(i, name)]
            rows.append({"层": layer.name, "参数": name, "值": params[key].value,
                         "单位": ("mm" if i == 0 else "nm") if name == "thickness"
                                 else "nm" if name in {"roughness_nm", "thickness_sigma_nm"}
                                 else "eV" if name.endswith("_eV") else "eV²" if name.endswith("_eV2")
                                 else "rad" if name.endswith("_rad") else "",
                         "拟合": spec["vary"], "标准误差": saved["stderr"][key] if saved else None})
    st.subheader("参数与厚度")
    parameters_table = pd.DataFrame(rows)
    st.dataframe(parameters_table, use_container_width=True)
    st.download_button("下载参数 CSV", parameters_table.to_csv(index=False).encode("utf-8-sig"),
                       file_name="parameters.csv", mime="text/csv")

    st.subheader("薄膜直流电导率与方阻")
    st.caption(("当前拟合参数" if saved else "当前模型初值（尚无当前输入的成功拟合结果）")
               + "；由自由载流子模型外推至零频，不是直接电学测量。方阻按薄膜主体厚度计算，不含粗糙层和其他层。")
    st.caption("σ₀ = ε₀(e/ℏ) A/γ（A 单位 eV²，γ 单位 eV）；ρ_opt 单位 Ω·cm 时 σ₀ = 100/ρ_opt。"
               "多个自由载流子项的电导率相加；R□ = 1/(σ₀ d)。")
    st.caption("EDR：σ₀ = ε₀(e/ℏ)·plasma_eV²/Γ(0)，能量参数单位 eV；Γ(0) 按完整过渡函数计算，不一定等于 gamma_low。")
    transport_rows = []
    for i, layer in enumerate(layers[1:], 1):
        try:
            estimate = estimate_transport(layer, i, params, mapping)
            sigma = estimate.conductivity
            resistance = estimate.sheet_resistance
            format_value = lambda v: "不可计算" if v is None else "∞" if np.isinf(v) else f"{v:.6g}"
            transport_rows.append({
                "薄膜": f"{i}: {layer.name}", "厚度 d (nm)": params[mapping[(i, "thickness")]].value,
                "Drude 分量 σ₀ (S/m)": format_value(sigma),
                "Drude 分量 σ₀ (S/cm)": format_value(None if sigma is None else sigma / 100),
                "仅 Drude 分量 R□ (Ω/□)": format_value(resistance),
                "薄膜主体总 σ₀ (S/m)": format_value(sigma if estimate.total_available else None),
                "薄膜主体总 R□ (Ω/□)": format_value(resistance if estimate.total_available else None),
                "说明": estimate.detail,
            })
        except ValueError as exc:
            st.error(f"{layer.name} 电学估算失败：{exc}")
    if transport_rows:
        transport_table = pd.DataFrame(transport_rows)
        st.dataframe(transport_table, use_container_width=True)
        st.download_button("下载薄膜电学估算 CSV", transport_table.to_csv(index=False).encode("utf-8-sig"),
                           file_name="film_transport.csv", mime="text/csv")
    else:
        st.caption("没有薄膜层；不对基底计算方阻。")
    st.caption("σ₀ 为零时，模型对应的方阻为 ∞。光学数据若远离低频区，直流外推可能不可靠；建议结合四探针或霍尔测量。")

    output = pd.DataFrame({"wavelength_nm": wavelengths, **calculated})
    for channel, (x, y) in spectra.items():
        output[f"{channel}_measured"] = pd.Series(y, index=x).reindex(wavelengths).to_numpy()
    for channel, setting in settings.items():
        output[f"{channel}_angle_deg"] = setting["angle"]
        output[f"{channel}_polarization"] = setting["polarization"]
    st.download_button("下载拟合光谱 CSV", output.to_csv(index=False).encode(),
                       file_name="spectra.csv", mime="text/csv")

    st.subheader("颜色与色差")
    st.caption("CIE D65 · 1931 2° 标准观察者 · ΔE00；反射与透射均以 D65 光照计算，色块为 sRGB 近似。测量须覆盖 380–780 nm，间距不超过 20 nm，不外推。")
    model_label = "拟合" if saved else "当前模型（初值）"
    st.caption("有完整测量时，模型使用同一测量采样并插值到 1 nm 以比较颜色；否则使用 1 nm 模型采样。没有测量覆盖的波段依赖模型外推，结果可能不可靠。"
               + (" 当前未完成联合拟合，模型颜色不代表拟合结果。" if not saved else ""))
    color_rows = []
    color_differences = []
    color_fig = go.Figure()
    color_cache = {}
    swatches = st.columns(3)
    for column, channel in zip(swatches, ("T", "Rf", "Rb")):
        with column:
            st.markdown(f"**{channel}**")
            computed = {}
            if channel in spectra:
                try:
                    computed["测量"] = spectral_color(*spectra[channel])
                except ValueError as exc:
                    st.warning(f"测量颜色不可用：{exc}")
            else:
                st.caption("测量颜色不可用：未导入光谱。")
            try:
                setting = settings[channel]
                model_wavelengths = visible_wavelengths(spectra[channel][0]) if "测量" in computed else VISIBLE_NM
                key = (setting["angle"], setting["polarization"], model_wavelengths.tobytes())
                if key not in color_cache:
                    color_cache[key] = simulate(layers, params, mapping, model_wavelengths, **setting)
                computed[model_label] = spectral_color(model_wavelengths, color_cache[key][channel])
            except (ValueError, FloatingPointError, OverflowError) as exc:
                st.warning(f"{model_label}颜色不可用：{exc}")
            for label, c in computed.items():
                st.markdown(f"{label}　{c.hex_color}")
                st.markdown(
                    f'<div aria-label="{label}色块" style="background:{c.hex_color};height:64px;'
                    'border:1px solid #888;border-radius:4px"></div>', unsafe_allow_html=True,
                )
                st.caption(f"L* {c.lab[0]:.3f}　a* {c.lab[1]:.3f}　b* {c.lab[2]:.3f}"
                           + ("　⚠ sRGB 色域外，色块已裁剪" if c.out_of_gamut else ""))
                color_rows.append({"光谱": channel, "类型": label, "L*": c.lab[0], "a*": c.lab[1],
                                   "b*": c.lab[2], "X": c.xyz[0], "Y": c.xyz[1], "Z": c.xyz[2],
                                   "sRGB": c.hex_color, "超出sRGB色域": c.out_of_gamut})
                color_fig.add_scatter(x=[c.lab[1]], y=[c.lab[2]], mode="markers",
                                      name=f"{channel} {label}",
                                      marker={"size": 12, "color": c.hex_color,
                                              "symbol": "circle" if label == "测量" else "diamond",
                                              "line": {"color": "#444", "width": 1}})
            if saved and "测量" in computed and model_label in computed:
                measured_color, fitted_color = computed["测量"], computed[model_label]
                delta, de = compare_colors(measured_color, fitted_color)
                color_differences.append({"光谱": channel, "ΔL*": delta[0], "Δa*": delta[1],
                                          "Δb*": delta[2], "ΔE00": de})
                color_fig.add_scatter(x=[measured_color.lab[1], fitted_color.lab[1]],
                                      y=[measured_color.lab[2], fitted_color.lab[2]],
                                      mode="lines", line={"color": "#888", "dash": "dot"},
                                      showlegend=False, hoverinfo="skip")
                st.caption(f"拟合 − 测量：ΔL* {delta[0]:+.3f}，Δa* {delta[1]:+.3f}，"
                           f"Δb* {delta[2]:+.3f}；ΔE00 {de:.3f}")
    if color_rows:
        st.caption("a*：负值偏绿、正值偏红；b*：负值偏蓝、正值偏黄。圆点为测量、菱形为模型，连线表示拟合偏差。")
        color_fig.add_hline(y=0, line_color="#999", line_width=1)
        color_fig.add_vline(x=0, line_color="#999", line_width=1)
        color_fig.update_layout(xaxis_title="a*（绿 ← 0 → 红）", yaxis_title="b*（蓝 ← 0 → 黄）",
                                yaxis={"scaleanchor": "x", "scaleratio": 1})
        st.plotly_chart(color_fig, use_container_width=True)
        st.dataframe(pd.DataFrame(color_rows), use_container_width=True)
        if color_differences:
            st.dataframe(pd.DataFrame(color_differences), use_container_width=True)
        result_rows = pd.DataFrame(color_rows).merge(pd.DataFrame(color_differences), on="光谱", how="left") if color_differences else pd.DataFrame(color_rows)
        st.download_button("下载颜色与色差 CSV", result_rows.to_csv(index=False).encode("utf-8-sig"),
                           file_name="color_analysis.csv", mime="text/csv")
    st.subheader("影响因素对比")
    st.caption("固定其他参数，分别关闭所有粗糙层、关闭厚度分布或将角度设为 0°，比较所导入光谱的模型变化和测量 RMSE；这不是重新拟合或不确定度估计。")
    if st.button("计算影响因素对比"):
        if not spectra:
            st.error("请先导入测量光谱。")
        else:
            comparisons = []
            with st.spinner("计算影响因素对比……"):
                for channel, (x, y) in spectra.items():
                    base = simulate(layers, params, mapping, x, **settings[channel])[channel]
                    base_rmse = np.sqrt(np.mean((base - y)**2))
                    for label, parameter in (("无粗糙层", "roughness_nm"),
                                             ("无厚度分布", "thickness_sigma_nm"),
                                             ("正入射", None)):
                        alternate = params.copy()
                        for i in range(1, len(layers)):
                            if parameter:
                                par = alternate[mapping[(i, parameter)]]
                                par.min = 0
                                par.value = 0
                        setting = dict(settings[channel])
                        if parameter is None:
                            setting["angle"] = 0.0
                        curve = simulate(layers, alternate, mapping, x, **setting)[channel]
                        comparisons.append({"光谱": channel, "对照": label,
                                            "模型变化 RMS": np.sqrt(np.mean((curve - base)**2)),
                                            "当前 RMSE": base_rmse,
                                            "对照 RMSE": np.sqrt(np.mean((curve - y)**2))})
            st.dataframe(pd.DataFrame(comparisons), use_container_width=True)
except (ValueError, FloatingPointError, OverflowError) as exc:
    st.error(f"计算失败: {exc}")
