"""Import two-column measured spectra."""

from io import BytesIO

import numpy as np
import pandas as pd


def read_spectrum(content, wavelength_unit="nm", signal_unit="fraction"):
    try:
        frame = pd.read_csv(BytesIO(content), sep=r"[,;\s]+", engine="python",
                            header=None, comment="#", encoding="utf-8-sig")
    except (UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError) as exc:
        raise ValueError(f"无法读取光谱文件: {exc}") from exc
    if frame.shape[1] != 2:
        raise ValueError("文件必须有两列：波长和光谱值。")
    numeric = frame.apply(pd.to_numeric, errors="coerce")
    if len(numeric) and numeric.iloc[0].isna().any():
        # A single textual header is allowed; later invalid rows are always errors.
        if frame.iloc[0].map(lambda x: isinstance(x, str) and not _is_number(x)).all():
            numeric = numeric.iloc[1:]
    if len(numeric) < 2 or numeric.isna().any().any():
        raise ValueError("至少需要两行有效数值；仅允许一行文本表头。")
    wavelength = numeric.iloc[:, 0].to_numpy(dtype=float, copy=True)
    signal = numeric.iloc[:, 1].to_numpy(dtype=float, copy=True)
    if wavelength_unit == "µm":
        wavelength *= 1000
    elif wavelength_unit != "nm":
        raise ValueError("不支持的波长单位。")
    if signal_unit == "%":
        signal /= 100
    elif signal_unit != "fraction":
        raise ValueError("不支持的光谱单位。")
    if not np.all(np.isfinite(wavelength)) or np.any(wavelength <= 0):
        raise ValueError("波长必须是正的有限数值。")
    if not np.all(np.isfinite(signal)) or np.any((signal < 0) | (signal > 1)):
        raise ValueError("光谱值必须在 0–1（或 0–100%）范围内。")
    order = np.argsort(wavelength)
    wavelength, signal = wavelength[order], signal[order]
    if np.any(np.diff(wavelength) == 0):
        raise ValueError("波长不能重复。")
    return wavelength, signal


def _is_number(value):
    try:
        float(value)
        return True
    except ValueError:
        return False
