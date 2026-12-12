"""Portable material models and sampled optical constants."""

import json

import numpy as np
import pandas as pd

from .engine import Layer, defaults, validate_layers


def material_json(layer, values, wavelengths, index, epsilon):
    parameters = {name: {**spec, "value": float(values[name]), "vary": name == "thickness"}
                  for name, spec in layer.parameters.items()}
    material = Layer(layer.name, layer.models, parameters, layer.table)
    validate_layers([material], material_only=True)
    return json.dumps({
        "format": "optifit-material", "version": 1,
        "name": material.name, "models": material.models, "parameters": material.parameters,
        "table": material.table,
        "optical_constants": {"wavelength_nm": np.asarray(wavelengths).tolist(),
                              "n": np.asarray(index.real).tolist(), "k": np.asarray(index.imag).tolist(),
                              "eps1": np.asarray(epsilon.real).tolist(), "eps2": np.asarray(epsilon.imag).tolist()},
    }, ensure_ascii=False, indent=2, allow_nan=False)


def load_material(content):
    try:
        data = json.loads(content)
        if not isinstance(data, dict) or data.get("format") != "optifit-material" or data.get("version") != 1:
            raise ValueError("不是受支持的 OptiFit 材料文件。")
        layer = Layer(data["name"], data["models"], data["parameters"], data.get("table"))
        if not isinstance(layer.name, str) or not isinstance(layer.models, list) or not isinstance(layer.parameters, dict):
            raise ValueError("材料字段格式无效。")
        for name, spec in defaults(layer.models, 100).items():
            if name in {"roughness_nm", "thickness_sigma_nm"}:
                layer.parameters.setdefault(name, spec)
        validate_layers([layer], material_only=True)
        return layer
    except (UnicodeDecodeError, json.JSONDecodeError, KeyError, TypeError, OverflowError) as exc:
        raise ValueError(f"材料 JSON 格式无效: {exc}") from exc


def load_table(content):
    try:
        frame = pd.read_csv(content)
        wavelength = pd.to_numeric(frame["wavelength_nm"], errors="raise").to_numpy()
        if {"n", "k"} <= set(frame.columns):
            n = pd.to_numeric(frame["n"], errors="raise").to_numpy()
            k = pd.to_numeric(frame["k"], errors="raise").to_numpy()
        elif {"eps1", "eps2"} <= set(frame.columns):
            eps1 = pd.to_numeric(frame["eps1"], errors="raise").to_numpy()
            eps2 = pd.to_numeric(frame["eps2"], errors="raise").to_numpy()
            if np.any(eps2 < 0):
                raise ValueError("eps2 必须非负。")
            refractive_index = np.lib.scimath.sqrt(eps1 + 1j * eps2)
            n, k = refractive_index.real, refractive_index.imag
        else:
            raise ValueError("需要 n,k 列或 eps1,eps2 列。")
        table = {"wavelength_nm": wavelength, "n": n, "k": k}
        order = np.argsort(table["wavelength_nm"])
        table = {key: np.asarray(value, dtype=float)[order].tolist() for key, value in table.items()}
        layer = Layer("表格材料", ["Tabulated n,k"], defaults(["Tabulated n,k"], 100), table)
        validate_layers([layer])
        return table
    except (KeyError, ValueError, TypeError, UnicodeDecodeError, pd.errors.ParserError) as exc:
        raise ValueError(f"表格 CSV 无效（需要 wavelength_nm 和 n,k 或 eps1,eps2 列）: {exc}") from exc
