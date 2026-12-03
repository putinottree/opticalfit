# OptiFit Studio

独立的 Python / Streamlit 光学常数反演软件。使用 pyElli 0.23.1 建立各向同性色散模型和计算相干薄膜光谱，使用 lmfit 的有界最小二乘拟合测量数据；Plotly 提供交互图表。

## 安装和运行

需要 Python 3.10–3.13，联网安装依赖。在项目根目录执行：

```bash
python -m venv .venv
# Linux/macOS:
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
streamlit run app.py
```

按终端提示在浏览器打开本地地址。此应用不依赖在线服务或材料数据库。仓库中的 `pyElli-0.23.1.zip` 是上游源码归档，正常安装从 PyPI 获取同版本的 pyElli。测试：`python -m pytest -q`。

## 使用

1. 在侧栏设置薄膜数量，界面按入射空气 → 薄膜 1 … 薄膜 N → 基底 → 空气排序。基底为非相干 **thick film**，厚度单位 **mm**；薄膜为相干 **thin film**，厚度单位 **nm**。
2. 每层的 Models 选择 Cauchy、Sellmeier、Drude-Lorentz、Tauc-Lorentz、Cody-Lorentz 或 Drude；不按材料类别限制，可以为同一层组合不同模型。设置初值、上下限并勾选需拟合的参数（包括厚度）。材料名称只是标签，同名层的参数互不绑定。
3. 选择波长和强度单位，上传任意一条或多条测量光谱：透射 T、薄膜侧正向反射 Rf、基底侧反向反射 Rb。CSV/TXT/DAT 必须为两列波长和强度，支持逗号、分号或空白分隔；可有一行文本表头，也可用 `#` 注释。波长可为 nm 或 µm，强度可为 0–1 或 0–100%。光谱的波长网格可以不同。
4. 点击“开始联合拟合”。残差以每个测量点的绝对强度差等权拼接，无插值和自动归一化；点数较多的光谱因而权重更高。界面展示拟合曲线、每层 n、k、eps1、eps2 与厚度，提供光谱、所选材料常数及参数 CSV 下载。未上传时显示初值模拟。改变输入后需重新拟合。

输入示例（选择 nm 和 fraction）：

```csv
wavelength,T
400,0.85
500,0.88
600,0.90
```

## 模型及计算约定

* 仅支持正入射、非偏振、各向同性、平行平整层和空气两侧，不支持散射、粗糙度、斜入射或非均匀厚度。薄膜按相干传输矩阵计算；基底内使用 Beer–Lambert 衰减和非相干多次反射级数。对吸收性基底，反向界面采用行波功率归一化的强度近似，强吸收和界面附近的干涉效应需独立验证；不适用于相干基底条纹。
* 选中的色散贡献在介电函数中相加，统一加一次 `eps_inf`（默认 1）。Cauchy 的 `n+ik` 先平方再减 1；Sellmeier 和 Lorentz 模型贡献减去自身常数背景 1；Tauc/Cody 直接相加。`n+ik = sqrt(eps1+i eps2)`，限制被动介质。组合模型可能过参数化，须根据物理知识约束参数并检验结果。
* Cauchy 的 n1/n2/k1/k2 使用 pyElli 的缩放约定；Sellmeier B 单位 µm²。Drude 以振子强度 A（eV²）和展宽 gamma（eV）表示，使用 pyElli 的零共振能 Lorentz 振子得到被动 Drude 形式 `-A/(E²+i gamma E)`；Drude-Lorentz 再加一个 Lorentz 振子。各模型的其余能量参数单位 eV，振子幅值采用 pyElli 约定。
* 为避免 Tauc-Lorentz 的非法区域，编辑的是 `E_minus_Eg > 0`、`C_over_E < 2`，实际 E = Eg + E_minus_Eg、C = E × C_over_E；Cody 的 Et = Eg + Et_minus_Eg。Cody-Lorentz 受 pyElli 插值范围限制，波长须在 50–10000 nm；Sellmeier 的共振点、Tauc 的带隙处等奇点必须避开测量波长和拟合范围。参数允许范围在界面及源码中定义。
* 非线性拟合依赖初值，可能存在局部极小值、参数相关性及多解；标准误差不等于系统误差。仅有光谱强度时 n、k 与厚度不一定可唯一辨识。应结合样品先验、不同光谱及独立测量验证，不能将拟合成功当作物理正确的证明。
