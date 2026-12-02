"""Normal-incidence optical model and bounded spectral inversion."""

from dataclasses import dataclass

import elli
import lmfit
import numpy as np


MODELS = ("Cauchy", "Sellmeier", "Drude-Lorentz", "Tauc-Lorentz", "Cody-Lorentz", "Drude")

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
}


@dataclass
class Layer:
    name: str
    models: list[str]
    parameters: dict[str, dict]


def defaults(models, thickness, substrate=False):
    """Create editable parameters with unique names within each layer."""
    data = {
        "thickness": dict(value=thickness, min=0.000001, max=100.0 if substrate else 100000.0, vary=not substrate),
        "eps_inf": dict(value=1.0, min=0.01, max=100.0, vary=False),
    }
    for model in models:
        for name, (value, lower, upper, vary) in SPECS[model].items():
            data[f"{model}.{name}"] = dict(value=value, min=lower, max=upper, vary=vary)
    return data


def validate_layers(layers):
    if not layers:
        raise ValueError("必须包含一个基底。")
    for layer in layers:
        if not layer.models or len(set(layer.models)) != len(layer.models):
            raise ValueError(f"{layer.name} 必须选择至少一个且不重复的模型。")
        if any(model not in SPECS for model in layer.models):
            raise ValueError(f"{layer.name} 包含未知模型。")
        expected = set(defaults(layer.models, 1))
        if set(layer.parameters) != expected:
            raise ValueError(f"{layer.name} 的参数与选定模型不一致。")
        for name, p in layer.parameters.items():
            vals = np.array([p["value"], p["min"], p["max"]], dtype=float)
            if not np.all(np.isfinite(vals)) or vals[1] >= vals[2] or not vals[1] <= vals[0] <= vals[2]:
                raise ValueError(f"{layer.name} / {name}: 必须满足有限的下限 < 上限，且初值在范围内。")
            if name == "thickness" and vals[1] <= 0:
                raise ValueError(f"{layer.name}: 厚度下限必须大于 0。")
            if name == "eps_inf" and vals[1] <= 0:
                raise ValueError(f"{layer.name}: eps_inf 下限必须大于 0。")
            # The physical domain is enforced for the entire optimizer search, not just its start.
            if "." in name:
                model, param = name.split(".", 1)
                required = SPECS[model][param]
                if vals[1] < required[1] or vals[2] > required[2]:
                    raise ValueError(f"{layer.name} / {name}: 范围必须位于 [{required[1]}, {required[2]}]。")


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


def _dispersion(models, values):
    # All selected contributions are summed in epsilon, with exactly one background.
    contributions = []
    for model in models:
        p = {key.split(".", 1)[1]: value for key, value in values.items() if key.startswith(model + ".")}
        if model == "Cauchy":
            contributions.append((elli.Cauchy(**p), 1.0))
        elif model == "Sellmeier":
            contributions.append((elli.Sellmeier().add(**p), 1.0))
        elif model == "Drude":
            contributions.append((elli.LorentzEnergy().add(A=p["A"], E=0, gamma=p["gamma"]), 1.0))
        elif model == "Drude-Lorentz":
            contributions.append((elli.LorentzEnergy().add(A=p["drude_A"], E=0, gamma=p["drude_gamma"])
                                  .add(A=p["lorentz_A"], E=p["lorentz_E"], gamma=p["lorentz_gamma"]), 1.0))
        elif model == "Tauc-Lorentz":
            energy = p["Eg"] + p["E_minus_Eg"]
            contributions.append((elli.TaucLorentz(Eg=p["Eg"]).add(A=p["A"], E=energy, C=p["C_over_E"] * energy), 0.0))
        elif model == "Cody-Lorentz":
            p["Et"] = p["Eg"] + p.pop("Et_minus_Eg")
            contributions.append((elli.CodyLorentz(**p), 0.0))

    class Combined(elli.Dispersion):
        single_params_template = {}
        rep_params_template = {}

        def dielectric_function(self, wavelength):
            epsilon = np.full(np.asarray(wavelength).shape, values["eps_inf"], dtype=complex)
            for dispersion, background in contributions:
                epsilon += dispersion.get_dielectric(wavelength) - background
            return epsilon

    return Combined()


def optical_constants(layer_index, layers, params, mapping, wavelength):
    wavelength = np.asarray(wavelength, dtype=float)
    dispersion = _dispersion(layers[layer_index].models, _values(layer_index, layers[layer_index], params, mapping))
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


def simulate(layers, params, mapping, wavelength):
    """Coherent films on a thick incoherent substrate, surrounded by air."""
    wavelength = np.asarray(wavelength, dtype=float)
    if wavelength.ndim != 1 or not len(wavelength) or np.any(~np.isfinite(wavelength)) or np.any(wavelength <= 0):
        raise ValueError("波长必须是正的有限数值。")
    indices = [optical_constants(i, layers, params, mapping, wavelength)[0] for i in range(len(layers))]
    materials = [_dispersion(layer.models, _values(i, layer, params, mapping)).get_mat()
                 for i, layer in enumerate(layers)]
    air = elli.Cauchy(n0=1).get_mat()
    substrate = materials[0]
    film_layers = [elli.Layer(materials[i], _values(i, layer, params, mapping)["thickness"])
                   for i, layer in enumerate(layers[1:], 1)]
    front = elli.Structure(air, film_layers, substrate).evaluate(wavelength, 0, solver=elli.Solver2x2)
    reverse = elli.Structure(substrate, list(reversed(film_layers)), air).evaluate(wavelength, 0, solver=elli.Solver2x2)
    back = elli.Structure(air, [], substrate).evaluate(wavelength, 0, solver=elli.Solver2x2)
    back_reverse = elli.Structure(substrate, [], air).evaluate(wavelength, 0, solver=elli.Solver2x2)
    d_nm = _values(0, layers[0], params, mapping)["thickness"] * 1e6
    attenuation = np.exp(-4 * np.pi * indices[0].imag * d_nm / wavelength)
    denominator = 1 - reverse.R * back_reverse.R * attenuation**2
    with np.errstate(all="ignore"):
        spectra = {
            "T": front.T * attenuation * back_reverse.T / denominator,
            "Rf": front.R + front.T * reverse.T * back_reverse.R * attenuation**2 / denominator,
            "Rb": back.R + back.T * back_reverse.T * reverse.R * attenuation**2 / denominator,
        }
    if not all(np.all(np.isfinite(x)) for x in spectra.values()):
        raise ValueError("光谱计算产生非有限值；请检查模型和参数。")
    return spectra


def fit(layers, spectra, max_nfev=1000):
    params, mapping = make_parameters(layers)
    if not spectra:
        raise ValueError("请至少导入一条光谱。")
    if not any(p.vary for p in params.values()):
        raise ValueError("请至少选择一个待拟合参数。")

    def residual(current):
        chunks = []
        for channel, (wavelength, measured) in spectra.items():
            chunks.append(simulate(layers, current, mapping, wavelength)[channel] - measured)
        return np.concatenate(chunks)

    initial = residual(params)
    if initial.size <= sum(p.vary for p in params.values()):
        raise ValueError("数据点数量必须大于待拟合参数数量。")
    result = lmfit.minimize(residual, params, method="least_squares", max_nfev=max_nfev)
    if not result.success:
        raise ValueError(f"拟合未收敛: {result.message}")
    return result, mapping
