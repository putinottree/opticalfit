"""Optical model and bounded spectral inversion."""

from copy import deepcopy
from dataclasses import dataclass

import elli
import lmfit
import numpy as np
from scipy.special import ndtr, ndtri

from optifit.dispersions.brendel_bormann import BrendelBormann
from optifit.dispersions.critical_point import CriticalPoint
from optifit.dispersions.extended_drude import ExtendedDrude
from optifit.dispersions.fano import Fano
from optifit.dispersions.gervais import Gervais


# value, lower bound, upper bound, vary by default
SPECS = {
    "Cauchy": {
        "n0": (1.5, 0.01, 10.0, True),
        "n1": (0.0, 0.0, 10000.0, False),
        "n2": (0.0, 0.0, 100000.0, False),
        "k0": (0.0, 0.0, 10.0, False),
        "k1": (0.0, 0.0, 10000.0, False),
        "k2": (0.0, 0.0, 100000.0, False),
    },
    "Sellmeier": {"A": (1.0, 0.0, 20.0, True), "B": (0.01, 0.0, 10000.0, False)},
    "Drude": {"A": (1.0, 0.0, 1000.0, True), "gamma": (0.1, 0.0001, 20.0, False)},
    "Extended Drude (EDR)": {
        "plasma_eV": (1.5, 0.0, 100.0, True),
        "gamma_low_eV": (0.1, 0.000001, 100.0, False),
        "gamma_high_eV": (0.4, 0.000001, 100.0, False),
        "crossover_eV": (1.0, 0.0, 100.0, False),
        "width_eV": (0.4, 0.000001, 100.0, False),
    },
    "Drude-Lorentz": {
        "drude_A": (1.0, 0.0, 1000.0, True),
        "drude_gamma": (0.1, 0.0001, 20.0, False),
        "lorentz_A": (5.0, 0.0, 1000.0, True),
        "lorentz_E": (3.0, 0.01, 30.0, False),
        "lorentz_gamma": (0.5, 0.0001, 20.0, False),
    },
    "Tauc-Lorentz": {
        "Eg": (1.0, 0.01, 20.0, True),
        "E_minus_Eg": (1.0, 0.01, 20.0, False),
        "A": (20.0, 0.0, 1000.0, True),
        "C_over_E": (0.5, 0.001, 1.99, False),
    },
    "Cody-Lorentz": {
        "Eg": (1.6, 0.01, 20.0, True),
        "Et_minus_Eg": (0.2, 0.001, 20.0, False),
        "A": (100.0, 0.0, 1000.0, True),
        "gamma": (2.4, 0.001, 20.0, False),
        "Ep": (0.8, 0.001, 20.0, False),
        "E0": (3.6, 0.01, 30.0, False),
        "Eu": (0.05, 0.001, 2.0, False),
    },
    "Constant n": {"n": (1.5, 0.01, 10.0, True)},
    "Cauchy custom": {"n0": (1.5, 0.01, 10.0, True), "f": (0.0, -10000.0, 10000.0, False), "e": (-2.0, -10.0, 10.0, False)},
    "Cauchy Urbach": {"n0": (1.5, 0.01, 10.0, True), "B": (0.0, -10.0, 10.0, False),
                       "C": (0.0, -10.0, 10.0, False), "D": (0.01, 0.0, 10.0, False),
                       "Eg": (2.0, 0.01, 20.0, False), "Eu": (0.5, 0.01, 20.0, False)},
    "Gaussian": {"A": (1.0, 0.0, 1000.0, True), "E": (3.0, 0.01, 30.0, False), "sigma": (1.0, 0.001, 30.0, False)},
    "Lorentz energy": {"A": (5.0, 0.0, 1000.0, True), "E": (3.0, 0.01, 30.0, False), "gamma": (0.5, 0.0001, 20.0, False)},
    "Brendel-Bormann": {"A_eV2": (1.0, 0.0, 1000.0, True), "E0_eV": (3.0, 0.0001, 100.0, False),
                        "gamma_eV": (0.3, 0.000001, 100.0, False), "sigma_eV": (0.3, 0.0, 100.0, False)},
    "Fano": {"A_eV2": (1.0, 0.0, 1000.0, True), "E0_eV": (3.0, 0.0001, 100.0, False),
             "gamma_eV": (0.3, 0.000001, 100.0, False), "q": (10.0, -100.0, 100.0, False)},
    "Critical Point": {"A": (1.0, 0.0, 1000.0, True), "E0_eV": (3.0, 0.0001, 100.0, False),
                       "gamma_eV": (0.3, 0.000001, 100.0, False), "bandwidth_eV": (5.0, 0.000001, 100.0, False),
                       "phase_rad": (0.0, -np.pi, np.pi, False), "dimension": (3, 0, 3, False)},
    "Gervais": {"TO_eV": (0.1, 0.000001, 100.0, True), "LO_minus_TO_eV": (0.02, 0.0, 100.0, False),
                "gamma_TO_eV": (0.01, 0.000001, 100.0, False),
                "gamma_LO_eV": (0.01, 0.000001, 100.0, False)},
    "Lorentz wavelength": {"A": (1.0, 0.0, 1000.0, True), "lambda_r": (300.0, 0.01, 100000.0, False), "gamma": (100.0, 0.001, 100000.0, False)},
    "Poles": {"A_ir": (0.1, 0.0, 1000.0, False), "A_uv": (1.0, 0.0, 1000.0, True), "E_uv": (6.0, 0.01, 100.0, False)},
    "Polynomial": {"e0": (1.0, -1000.0, 1000.0, False), "f": (0.0, -1000.0, 1000.0, True), "e": (1.0, -10.0, 10.0, False)},
    "Sellmeier custom": {"A": (0.1, 0.0, 1000.0, True), "e_A": (2.0, -10.0, 10.0, False),
                          "B": (0.01, 0.000001, 10000.0, False), "e_B": (1.0, -10.0, 10.0, False)},
    "Drude energy (pyElli)": {"A": (1.0, 0.0, 1000.0, True), "gamma": (0.1, 0.0001, 20.0, False)},
    "Drude resistivity (pyElli)": {"rho_opt": (0.001, 0.00000001, 100.0, True), "tau_fs": (10.0, 0.001, 10000.0, False)},
    "Tanguy": {"A": (1.0, 0.0, 1000.0, True), "d": (3.0, 1.01, 3.0, False),
               "gamma": (0.1, 0.001, 10.0, False), "R": (0.1, 0.001, 10.0, False),
               "Eg": (2.0, 0.01, 20.0, False), "a": (0.0, 0.0, 1000.0, False),
               "b": (100.0, 0.0, 10000.0, False)},
    "Tabulated n,k": {},
}
MODELS = tuple(SPECS)


def model_instances(models):
    """Keep legacy names for the first occurrence; suffix further instances."""
    counts = {}
    for model in models:
        counts[model] = counts.get(model, 0) + 1
        yield model, model if counts[model] == 1 else f"{model}#{counts[model]}"


def oscillator_count(models):
    # These are composite models with two independently parameterized terms.
    return sum(2 if model in {"Drude-Lorentz", "Poles", "Tanguy"} else 1 for model in models)


@dataclass
class Layer:
    name: str
    models: list[str]
    parameters: dict[str, dict]
    table: dict | None = None


def defaults(models, thickness, substrate=False):
    """Create editable parameters with unique names within each layer."""
    data = {
        "thickness": dict(value=thickness, min=0.000001, max=100.0 if substrate else 100000.0, vary=not substrate),
        "eps_inf": dict(value=1.0, min=0.01, max=100.0, vary=False),
        "roughness_nm": dict(value=0.0, min=0.0, max=1000.0, vary=False),
        "thickness_sigma_nm": dict(value=0.0, min=0.0, max=1000.0, vary=False),
    }
    for model, instance in model_instances(models):
        for name, (value, lower, upper, vary) in SPECS[model].items():
            data[f"{instance}.{name}"] = dict(value=value, min=lower, max=upper, vary=vary)
    return data


def carry_parameters(prior, models, thickness, substrate=False):
    """Keep the parameters of unchanged slots when occurrence numbers shift."""
    data = defaults(models, thickness, substrate)
    if not prior:
        return data
    old_parameters = prior.get("parameters", {})
    for name in ("thickness", "eps_inf", "roughness_nm", "thickness_sigma_nm"):
        if name in old_parameters:
            data[name] = old_parameters[name].copy()
    old_instances = list(model_instances(prior.get("models", [])))
    new_instances = list(model_instances(models))
    for (old_model, old_instance), (new_model, new_instance) in zip(old_instances, new_instances):
        if old_model != new_model:
            continue
        for param in SPECS[new_model]:
            old_name = f"{old_instance}.{param}"
            if old_name in old_parameters:
                data[f"{new_instance}.{param}"] = old_parameters[old_name].copy()
    return data


def validate_layers(layers, material_only=False):
    if not layers:
        raise ValueError("必须包含一个基底。")
    for i, layer in enumerate(layers):
        if not isinstance(layer.models, list) or not layer.models:
            raise ValueError(f"{layer.name} 必须选择至少一个模型。")
        if any(not isinstance(model, str) or model not in SPECS for model in layer.models):
            raise ValueError(f"{layer.name} 包含未知模型。")
        limit = 6 if material_only or i > 0 else 3
        if oscillator_count(layer.models) > limit:
            raise ValueError(f"{layer.name}: 振子数不能超过 {limit}（Drude-Lorentz、Poles、Tanguy 计为 2）。")
        expected = set(defaults(layer.models, 1))
        if set(layer.parameters) != expected:
            raise ValueError(f"{layer.name} 的参数与选定模型不一致。")
        if "Tabulated n,k" in layer.models:
            if layer.models != ["Tabulated n,k"]:
                raise ValueError(f"{layer.name}: 表格材料不能与其他模型组合。")
            if layer.parameters["eps_inf"]["value"] != 1 or layer.parameters["eps_inf"]["vary"]:
                raise ValueError(f"{layer.name}: 表格材料的 eps_inf 必须固定为 1。")
            try:
                w = np.asarray(layer.table["wavelength_nm"], dtype=float)
                n = np.asarray(layer.table["n"], dtype=float)
                k = np.asarray(layer.table["k"], dtype=float)
            except (TypeError, KeyError, ValueError) as exc:
                raise ValueError(f"{layer.name}: 表格材料缺少有效的 wavelength_nm、n、k。") from exc
            if (w.ndim != 1 or len(w) < 2 or n.shape != w.shape or k.shape != w.shape
                    or not np.isfinite(w).all() or not np.isfinite(n).all() or not np.isfinite(k).all()
                    or np.any(w <= 0) or np.any(np.diff(w) <= 0) or np.any(n < 0) or np.any(k < 0)):
                raise ValueError(f"{layer.name}: 表格需要升序正波长和非负有限 n、k。")
        instances = {instance: model for model, instance in model_instances(layer.models)}
        for name, p in layer.parameters.items():
            if not isinstance(p, dict) or not isinstance(p.get("vary"), (bool, np.bool_)):
                raise ValueError(f"{layer.name} / {name}: 参数格式或拟合开关无效。")
            vals = np.array([p["value"], p["min"], p["max"]], dtype=float)
            if not np.all(np.isfinite(vals)) or vals[1] >= vals[2] or not vals[1] <= vals[0] <= vals[2]:
                raise ValueError(f"{layer.name} / {name}: 必须满足有限的下限 < 上限，且初值在范围内。")
            if name == "thickness" and vals[1] <= 0:
                raise ValueError(f"{layer.name}: 厚度下限必须大于 0。")
            if name == "eps_inf" and vals[1] <= 0:
                raise ValueError(f"{layer.name}: eps_inf 下限必须大于 0。")
            if name in {"roughness_nm", "thickness_sigma_nm"} and vals[1] < 0:
                raise ValueError(f"{layer.name} / {name}: 下限不能为负。")
            if not material_only and i == 0 and name in {"roughness_nm", "thickness_sigma_nm"} and (vals[0] != 0 or p["vary"]):
                raise ValueError(f"{layer.name}: 基底不支持 {name}，请固定为 0。")
            # The physical domain is enforced for the entire optimizer search, not just its start.
            if "." in name:
                instance, param = name.split(".", 1)
                required = SPECS[instances[instance]][param]
                if vals[1] < required[1] or vals[2] > required[2]:
                    raise ValueError(f"{layer.name} / {name}: 范围必须位于 [{required[1]}, {required[2]}]。")
                if instances[instance] == "Critical Point" and param == "dimension":
                    if vals[0] not in (0, 1, 2, 3) or p["vary"]:
                        raise ValueError(f"{layer.name} / {name}: 维度须固定为 0、1、2 或 3，不能连续拟合。")
                if instances[instance] == "Critical Point" and param == "bandwidth_eV":
                    if layer.parameters[f"{instance}.dimension"]["value"] in (0, 1) and p["vary"]:
                        raise ValueError(f"{layer.name} / {name}: 0D/1D 不使用带宽参数，不能勾选拟合。")
    if not material_only:
        varying = [layer for layer in layers[1:] if layer.parameters["thickness_sigma_nm"]["vary"]
                   or layer.parameters["thickness_sigma_nm"]["value"] > 0]
        if len(varying) > 1:
            raise ValueError("一次仅支持一层薄膜的非均匀厚度。")


def make_parameters(layers):
    validate_layers(layers)
    result = lmfit.Parameters()
    mapping = {}
    for i, layer in enumerate(layers):
        for j, (name, spec) in enumerate(layer.parameters.items()):
            key = f"p{i}_{j}"
            result.add(key, value=float(spec["value"]), min=float(spec["min"]),
                       max=float(spec["max"]), vary=bool(spec["vary"]))
            mapping[(i, name)] = key
    return result, mapping


def _values(layer_index, layer, params, mapping):
    return {name: params[mapping[(layer_index, name)]].value for name in layer.parameters}


def _dispersion(models, values, table=None):
    contributions = []
    factors = []
    for model, instance in model_instances(models):
        p = {key.split(".", 1)[1]: value for key, value in values.items() if key.startswith(instance + ".")}
        if model == "Cauchy":
            contributions.append((elli.Cauchy(**p), 1.0))
        elif model == "Sellmeier":
            contributions.append((elli.Sellmeier().add(**p), 1.0))
        elif model == "Drude":
            contributions.append((elli.LorentzEnergy().add(A=p["A"], E=0, gamma=p["gamma"]), 1.0))
        elif model == "Extended Drude (EDR)":
            contributions.append((ExtendedDrude(**p), 0.0))
        elif model == "Drude-Lorentz":
            contributions.append((elli.LorentzEnergy().add(A=p["drude_A"], E=0, gamma=p["drude_gamma"])
                                  .add(A=p["lorentz_A"], E=p["lorentz_E"], gamma=p["lorentz_gamma"]), 1.0))
        elif model == "Tauc-Lorentz":
            energy = p["Eg"] + p["E_minus_Eg"]
            contributions.append((elli.TaucLorentz(Eg=p["Eg"]).add(A=p["A"], E=energy, C=p["C_over_E"] * energy), 0.0))
        elif model == "Cody-Lorentz":
            p["Et"] = p["Eg"] + p.pop("Et_minus_Eg")
            contributions.append((elli.CodyLorentz(**p), 0.0))
        elif model == "Constant n":
            contributions.append((elli.ConstantRefractiveIndex(**p), 1.0))
        elif model == "Cauchy custom":
            contributions.append((elli.CauchyCustomExponent(n0=p["n0"]).add(f=p["f"], e=p["e"]), 1.0))
        elif model == "Cauchy Urbach":
            contributions.append((elli.CauchyUrbach(**p), 1.0))
        elif model == "Gaussian":
            contributions.append((elli.Gaussian().add(**p), 0.0))
        elif model == "Brendel-Bormann":
            contributions.append((BrendelBormann(**p), 0.0))
        elif model == "Fano":
            contributions.append((Fano(**p), 0.0))
        elif model == "Critical Point":
            contributions.append((CriticalPoint(**p), 0.0))
        elif model == "Gervais":
            factors.append(Gervais(**p))
        elif model == "Lorentz energy":
            contributions.append((elli.LorentzEnergy().add(**p), 1.0))
        elif model == "Lorentz wavelength":
            contributions.append((elli.LorentzLambda().add(**p), 1.0))
        elif model == "Poles":
            contributions.append((elli.Poles(**p), 0.0))
        elif model == "Polynomial":
            contributions.append((elli.Polynomial(e0=p["e0"]).add(f=p["f"], e=p["e"]), 0.0))
        elif model == "Sellmeier custom":
            contributions.append((elli.SellmeierCustomExponent().add(**p), 0.0))
        elif model == "Drude energy (pyElli)":
            contributions.append((elli.DrudeEnergy(**p), 0.0))
        elif model == "Drude resistivity (pyElli)":
            contributions.append((elli.DrudeResistivity(rho_opt=p["rho_opt"], tau=p["tau_fs"] * 1e-15), 0.0))
        elif model == "Tanguy":
            contributions.append((elli.Tanguy(**p), 1.0))
        elif model == "Tabulated n,k":
            contributions.append((elli.Table(lbda=table["wavelength_nm"],
                                             n=np.array(table["n"]) + 1j * np.array(table["k"])), 1.0))

    class Combined(elli.Dispersion):
        single_params_template = {}
        rep_params_template = {}

        def dielectric_function(self, wavelength):
            epsilon = np.full(np.asarray(wavelength).shape, values["eps_inf"], dtype=complex)
            for factor in factors:
                epsilon *= 1 + factor.get_dielectric(wavelength)
            for dispersion, background in contributions:
                epsilon += dispersion.get_dielectric(wavelength) - background
            return epsilon

    return Combined()


def optical_constants(layer_index, layers, params, mapping, wavelength):
    wavelength = np.asarray(wavelength, dtype=float)
    dispersion = _dispersion(layers[layer_index].models, _values(layer_index, layers[layer_index], params, mapping), layers[layer_index].table)
    with np.errstate(all="ignore"):
        epsilon = dispersion.get_dielectric(wavelength)
        index = dispersion.get_refractive_index(wavelength)
    if not np.all(np.isfinite(epsilon)) or not np.all(np.isfinite(index)):
        raise ValueError(f"{layers[layer_index].name}: 色散计算产生非有限值；请检查波长、共振和参数范围。")
    if np.any(index.real < 0) or np.any(index.imag < -1e-10):
        raise ValueError(f"{layers[layer_index].name}: 色散结果不是被动介质 (n ≥ 0, k ≥ 0)。")
    if layer_index == 0 and np.any(index.real <= 0):
        raise ValueError(f"{layers[layer_index].name}: 厚基底需要 n > 0 才能使用行波功率归一化。")
    return index, epsilon


def simulate(layers, params, mapping, wavelength, angle=0.0, polarization="unpolarized"):
    """Average incoherent substrate spectra over an optional thickness distribution."""
    wavelength = np.asarray(wavelength, dtype=float)
    if wavelength.ndim != 1 or not len(wavelength) or np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
        raise ValueError("波长必须是正的有限数值。")
    if not np.isfinite(angle) or not 0 <= angle < 90:
        raise ValueError("入射角必须在 [0, 90) 度。")
    if polarization not in ("unpolarized", "s", "p"):
        raise ValueError("偏振状态必须是 unpolarized、s 或 p。")
    indices = [optical_constants(i, layers, params, mapping, wavelength)[0] for i in range(len(layers))]
    if angle and np.any(np.abs(indices[0].imag) > 1e-10):
        raise ValueError("斜入射暂不支持吸收基底；请使用透明基底或正入射。")
    if angle and np.any(indices[0].real <= np.sin(np.deg2rad(angle))):
        raise ValueError("斜入射要求基底中存在传播波，请检查基底折射率与入射角。")
    materials = [_dispersion(layer.models, _values(i, layer, params, mapping), layer.table).get_mat()
                 for i, layer in enumerate(layers)]
    air = elli.Cauchy(n0=1).get_mat()
    substrate = materials[0]
    values = [_values(i, layer, params, mapping) for i, layer in enumerate(layers)]
    distributed = [i for i in range(1, len(layers)) if values[i]["thickness_sigma_nm"] > 0]
    if len(distributed) > 1:
        raise ValueError("一次仅支持一层薄膜的非均匀厚度。")
    internal_angle = np.rad2deg(np.arcsin(np.sin(np.deg2rad(angle)) / indices[0].real)) if angle else 0
    back = elli.Structure(air, [], substrate).evaluate(wavelength, angle, solver=elli.Solver2x2)
    back_reverse = elli.Structure(substrate, [], air).evaluate(wavelength, internal_angle, solver=elli.Solver2x2)
    d_nm = _values(0, layers[0], params, mapping)["thickness"] * 1e6
    attenuation = np.exp(-4 * np.pi * indices[0].imag * d_nm / wavelength)

    def at_thickness(replacement=None):
        film_layers = []
        for i in range(1, len(layers)):
            roughness = values[i]["roughness_nm"]
            if roughness > 0:
                film_layers.append(elli.Layer(elli.BruggemanEMA(materials[i], air, 0.5), roughness))
            d = replacement if distributed and distributed[0] == i else values[i]["thickness"]
            film_layers.append(elli.Layer(materials[i], d))
        front = elli.Structure(air, film_layers, substrate).evaluate(wavelength, angle, solver=elli.Solver2x2)
        reverse = elli.Structure(substrate, list(reversed(film_layers)), air).evaluate(wavelength, internal_angle, solver=elli.Solver2x2)
        per_pol = []
        for k in ([0, 1] if polarization == "unpolarized" else [0] if polarization == "p" else [1]):
            rf, tf = front.R_matrix[:, k, k], front.T_matrix[:, k, k]
            rr, tr = reverse.R_matrix[:, k, k], reverse.T_matrix[:, k, k]
            rb, tb = back.R_matrix[:, k, k], back.T_matrix[:, k, k]
            rbr, tbr = back_reverse.R_matrix[:, k, k], back_reverse.T_matrix[:, k, k]
            with np.errstate(all="ignore"):
                denom = 1 - rr * rbr * attenuation**2
                per_pol.append(np.array([tf * attenuation * tbr / denom,
                                          rf + tf * tr * rbr * attenuation**2 / denom,
                                          rb + tb * tbr * rr * attenuation**2 / denom]))
        result = np.mean(per_pol, axis=0)
        if not np.all(np.isfinite(result)):
            raise ValueError("光谱计算产生非有限值；请检查模型和参数。")
        return result

    if not distributed:
        result = at_thickness()
    else:
        vals = values[distributed[0]]
        mu, sigma = vals["thickness"], vals["thickness_sigma_nm"]
        lower_cdf = ndtr(-mu / sigma)
        previous = None
        for count in (16, 32, 64, 128, 256):
            nodes, weights = np.polynomial.legendre.leggauss(count)
            samples = mu + sigma * ndtri(lower_cdf + (1 - lower_cdf) * (nodes + 1) / 2)
            result = sum(weight * at_thickness(sample) for sample, weight in zip(samples, weights)) / 2
            if previous is not None and np.max(np.abs(result - previous)) < 1e-5:
                break
            previous = result
        else:
            raise ValueError("非均匀厚度积分未收敛；请缩小厚度标准差或改变波段。")
    return dict(zip(("T", "Rf", "Rb"), result))


def fit(layers, spectra, max_nfev=1000, settings=None):
    params, mapping = make_parameters(layers)
    if not spectra:
        raise ValueError("请至少导入一条光谱。")
    if not any(p.vary for p in params.values()):
        raise ValueError("请至少选择一个待拟合参数。")
    for i, layer in enumerate(layers[1:], 1):
        sigma = params[mapping[(i, "thickness_sigma_nm")]]
        if sigma.vary and sigma.value <= 0:
            raise ValueError(f"{layer.name}: 拟合厚度标准差时初值必须大于 0。")

    def residual(current):
        chunks = []
        for channel, (wavelength, measured) in spectra.items():
            chunks.append(simulate(layers, current, mapping, wavelength, **(settings or {}).get(channel, {}))[channel] - measured)
        return np.concatenate(chunks)

    initial = residual(params)
    if initial.size <= sum(p.vary for p in params.values()):
        raise ValueError("数据点数量必须大于待拟合参数数量。")
    result = lmfit.minimize(residual, params, method="least_squares", max_nfev=max_nfev)
    if not result.success:
        raise ValueError(f"拟合未收敛: {result.message}")
    return result, mapping


def scan_thickness(layers, spectra, layer_index, start, stop, count, n_initial, n_min, n_max, settings=None):
    """Optimize constant n and thickness from multiple thickness seeds."""
    if not 0 < layer_index < len(layers):
        raise ValueError("请选择要扫描的薄膜。")
    if not (np.isfinite([start, stop, n_initial, n_min, n_max]).all()
            and 0 < start <= stop and count >= 2 and 0 < n_min < n_max
            and 0.01 <= n_min <= n_initial <= n_max <= 10):
        raise ValueError("扫描范围、点数或折射率初值/范围无效。")
    bounds = layers[layer_index].parameters["thickness"]
    if start < bounds["min"] or stop > bounds["max"]:
        raise ValueError("扫描范围必须在该薄膜厚度参数的上下限之内。")
    work = deepcopy(layers)
    for layer in work:
        for spec in layer.parameters.values():
            spec["vary"] = False
    target = work[layer_index]
    target.models = ["Cauchy"]
    target.table = None
    target.parameters = defaults(target.models, start)
    for spec in target.parameters.values():
        spec["vary"] = False
    target.parameters["thickness"].update(min=bounds["min"], max=bounds["max"], vary=True)
    target.parameters["Cauchy.n0"].update(value=n_initial, min=n_min, max=n_max, vary=True)
    best = None
    records = []
    for seed in np.linspace(start, stop, int(count)):
        target.parameters["thickness"]["value"] = float(seed)
        try:
            result, mapping = fit(work, spectra, settings=settings)
        except (ValueError, FloatingPointError, OverflowError) as exc:
            records.append({"初始厚度 (nm)": seed, "状态": str(exc), "RMSE": None})
            continue
        rmse = float(np.sqrt(np.mean(result.residual ** 2)))
        records.append({"初始厚度 (nm)": seed, "状态": "收敛", "RMSE": rmse,
                        "拟合厚度 (nm)": result.params[mapping[(layer_index, "thickness")]].value,
                        "拟合 n": result.params[mapping[(layer_index, "Cauchy.n0")]].value})
        if best is None or rmse < best["rmse"]:
            best = {"n": result.params[mapping[(layer_index, "Cauchy.n0")]].value,
                    "thickness": result.params[mapping[(layer_index, "thickness")]].value,
                    "rmse": rmse}
    if best is None:
        raise ValueError("所有扫描初值均未收敛: " + "; ".join(str(r["状态"]) for r in records))
    return best, records


def apply_scan_result(layer, best):
    """Transfer the transparent baseline without counting index-model baselines twice."""
    updated = deepcopy(layer)
    if "Tabulated n,k" in updated.models:
        raise ValueError("表格材料不能接收扫描背景；请先选择参数化模型。")
    epsilon = best["n"] ** 2
    eps_spec = updated.parameters["eps_inf"]
    if not eps_spec["min"] <= epsilon <= eps_spec["max"]:
        raise ValueError("拟合 n² 超出目标层 eps_inf 的上下限，请调整范围。")
    d_spec = updated.parameters["thickness"]
    if not d_spec["min"] <= best["thickness"] <= d_spec["max"]:
        raise ValueError("扫描厚度超出目标层厚度上下限。")
    baselines = {"Cauchy": ("n0", 1.0), "Cauchy custom": ("n0", 1.0),
                 "Cauchy Urbach": ("n0", 1.0), "Constant n": ("n", 1.0),
                 "Polynomial": ("e0", 0.0)}
    for model, instance in model_instances(updated.models):
        if model in baselines:
            parameter, value = baselines[model]
            name = f"{instance}.{parameter}"
            spec = updated.parameters[name]
            if not spec["min"] <= value <= spec["max"]:
                raise ValueError(f"{name} 的范围须包含 {value}，避免重复计入折射率背景。")
            spec["value"] = value
    updated.parameters["thickness"]["value"] = best["thickness"]
    eps_spec["value"] = epsilon
    return updated
