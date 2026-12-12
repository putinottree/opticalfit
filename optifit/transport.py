"""Model-derived DC transport estimates for individual thin film cores."""

from dataclasses import dataclass
from math import inf, isfinite

from scipy.constants import e, epsilon_0, hbar

from optifit.dispersions.extended_drude import ExtendedDrude
from optifit.engine import model_instances


@dataclass(frozen=True)
class TransportEstimate:
    conductivity: float | None
    sheet_resistance: float | None
    total_available: bool
    detail: str


def estimate_transport(layer, layer_index, params, mapping):
    """Estimate the DC Drude contribution in S/m and its nominal Ω/sq.

    The inverse of a partial sheet conductance is not the total sheet resistance.
    """
    def value(name):
        number = params[mapping[(layer_index, name)]].value
        if not isfinite(number):
            raise ValueError(f"{layer.name} / {name}: 电学计算参数必须有限。")
        return number

    contributions = []
    uncertain = []
    warnings = []
    for model, instance in model_instances(layer.models):
        if model in {"Drude", "Drude energy (pyElli)"}:
            amplitude, gamma = value(f"{instance}.A"), value(f"{instance}.gamma")
            if amplitude < 0 or gamma <= 0:
                raise ValueError(f"{layer.name} / {instance}: A 必须非负，gamma 必须大于零。")
            contributions.append(epsilon_0 * e / hbar * amplitude / gamma)
        elif model == "Extended Drude (EDR)":
            dispersion = ExtendedDrude(**{
                key: value(f"{instance}.{key}") for key in ExtendedDrude.single_params_template
            })
            contributions.append(dispersion.dc_conductivity())
            warnings.append(f"{instance}: Γ(0)={dispersion.damping(0):.6g} eV；"
                            "频率依赖阻尼的图片公式不保证 KK 因果一致性")
        elif model == "Drude-Lorentz":
            amplitude, gamma = value(f"{instance}.drude_A"), value(f"{instance}.drude_gamma")
            if amplitude < 0 or gamma <= 0:
                raise ValueError(f"{layer.name} / {instance}: drude_A 必须非负，drude_gamma 必须大于零。")
            contributions.append(epsilon_0 * e / hbar * amplitude / gamma)
        elif model == "Drude resistivity (pyElli)":
            rho = value(f"{instance}.rho_opt")
            if rho <= 0:
                raise ValueError(f"{layer.name} / {instance}: rho_opt 必须大于零。")
            contributions.append(100 / rho)
        elif model in {"Cody-Lorentz", "Tanguy"}:
            uncertain.append(instance)
        elif model == "Poles" and value(f"{instance}.A_ir") != 0:
            uncertain.append(instance + "（无阻尼 IR 极点）")
        if model in {"Drude energy (pyElli)", "Drude resistivity (pyElli)"}:
            warnings.append(instance + " 的 ε₁ 符号不同于物理 Drude，KK 一致性需独立核查")

    if not contributions:
        return TransportEstimate(None, None, False, "不可计算：没有支持的自由载流子模型。")

    thickness = value("thickness")
    if thickness <= 0:
        raise ValueError(f"{layer.name}: 薄膜厚度必须大于零。")
    conductivity = sum(contributions)
    if not isfinite(conductivity):
        raise ValueError(f"{layer.name}: 电导率超出数值范围。")
    sheet_resistance = 1 / (conductivity * thickness * 1e-9) if conductivity else inf

    if uncertain:
        warnings.append("、".join(uncertain) + " 的直流贡献不可可靠确定；仅显示 Drude 分量，不能视为总电导率或总方阻")
    if any(model == "Fano" for model in layer.models):
        warnings.append("Fano 连续背景须另建模型；直流外推仅包含已建模项")
    if any(model == "Gervais" for model in layer.models):
        warnings.append("Gervais 因子仅修饰 ε∞，自由载流子项单独相加；未模拟声子-载流子耦合")
    if value("roughness_nm") > 0:
        warnings.append("不包含粗糙层导电贡献")
    if value("thickness_sigma_nm") > 0:
        warnings.append("厚度分布非零，方阻仅按截断前位置参数 d 估算，并非横向非均匀膜的有效方阻")
    return TransportEstimate(conductivity, sheet_resistance, not uncertain,
                             "；".join(warnings) if warnings else "均匀薄膜主体估算，不含基底及其他层。")
