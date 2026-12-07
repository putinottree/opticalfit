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
2. 每层通过“模型槽位数”和各槽位的 Models 选择模型，同一模型可重复使用，也可与不同模型组合；薄膜最多 6 项，基底最多 3 项。每个实例有独立参数和拟合开关；同一种模型的第二项起以 `#2`、`#3` 区分，例如 `Tauc-Lorentz#2.A`。各实例介电贡献相加，`eps_inf` 只加一次。模型组合需要按物理先验检查，不能将模型相加视为材料组分混合。设置初值、上下限并勾选需拟合的参数（包括厚度）。材料名称只是标签，同名层的参数互不绑定。
3. 选择波长和强度单位，上传任意一条或多条测量光谱：透射 T、薄膜侧正向反射 Rf、基底侧反向反射 Rb。CSV/TXT/DAT 必须为两列波长和强度，支持逗号、分号或空白分隔；可有一行文本表头，也可用 `#` 注释。波长可为 nm 或 µm，强度可为 0–1 或 0–100%。光谱的波长网格可以不同。
4. 可选第一阶段：选定一层薄膜，设置厚度扫描范围、初值数和透明常数 n 的初值及范围（背景介电常数为 n²）。每个厚度种子都会独立优化该层 n 和厚度，其余层固定，选择 RMSE 最低的成功结果；结果自动写回该层的厚度和 `eps_inf = n²`。扫描范围须位于薄膜厚度上下限中。为避免背景重复，Cauchy、Cauchy custom、Cauchy Urbach 的 `n0` 及 Constant n 的 `n` 重置为 1，Polynomial 的 `e0` 重置为 0；其参数范围必须包含该值。其他参数保留。先选好或之后添加振子模型，再进行第二阶段；非零振子贡献会改变第一阶段的 n。第一阶段的透明近似不能描述吸收，仅作为初值，不保证找到全局最优。
5. 点击“开始联合拟合”，对勾选的参数进行第二阶段优化。成功结果自动写回表格，之后继续拟合或添加模型时会保留未更改槽位的拟合值，新振子使用自己的初值；检查拟合开关、上下限并继续拟合。同型号实例按在槽位中的出现顺序编号：更改前面的同型号槽位时，后面的未更改槽位重新编号但保留原来的参数；更改某个槽位的模型或移除末尾实例再加入时，该槽位使用默认值。修改输入后旧的拟合状态不再适用，但已写回的初值保留。残差以每个测量点的绝对强度差等权拼接，无插值和自动归一化；点数较多的光谱因而权重更高。
6. 在“查看材料”选择目标层，下载光学常数 CSV 或保存包含模型、参数与光学常数的材料 JSON。下次在目标层导入 JSON 并点击“应用导入材料”；该层色散参数默认固定，厚度属于样品而不是材料，导入时保留该层当前厚度及其拟合设置。其他层的拟合开关不变；若只需拟合该材料厚度，检查并固定其余层参数后加载新光谱拟合。材料文件没有对类似材料的普适性保证。

也可在目标层选择 `Tabulated n,k` 并上传 CSV（列名 `wavelength_nm,n,k`，或 `wavelength_nm,eps1,eps2`）；按波长线性插值 n 和 k，不外推。表格材料不能与其他模型组合，背景固定为 1，拟合时仅使用固定表格及厚度。保存的材料 JSON 中包含采样光学常数及原模型；导入 JSON 恢复原模型而非转成插值表。可使用导出的光学常数 CSV 作为独立表格导入。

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
* 新增 Constant n、Cauchy custom、Cauchy Urbach、Gaussian、Lorentz energy、Lorentz wavelength、Poles、Polynomial、Sellmeier custom、Drude energy (pyElli)、Drude resistivity (pyElli)、Tanguy；参数及计算对应 pyElli 0.23.1。每个槽位对应一个独立的 pyElli 模型实例；为限制复合项数，Drude-Lorentz（Drude 与 Lorentz）、Poles（IR 与 UV 极点）、Tanguy（激子与背景极点）各计 2 项，其余每槽位计 1 项，表格只可单独使用。这是软件计数约定，并非所有模型都是真正的单个振子。旧版无重复模型材料 JSON 可直接导入；超过目标层上限的材料会被拒绝。
* `tau_fs` 为散射时间 fs，传给 pyElli 时乘 10⁻¹⁵ 秒。Constant n、Cauchy custom、Cauchy Urbach 的折射率先平方并减 1，Lorentz、Tanguy 减 1，其余直接相加。Polynomial 含自身 `e0`，与 `eps_inf` 会叠加，建议只拟合其中一个。`Drude energy (pyElli)` 和 `Drude resistivity (pyElli)` 原样使用 pyElli 公式，与原有物理 Drude 的实部符号不同，请按需要选择。波长相关参数单位参见 pyElli 文档；极点及特殊参数可能引发数值奇异，须避开数据波段。
* 图片中的 `base_dispersion`、`__init__` 不是模型；自定义公式、椭偏伪介电函数及 SpectraRay 专用文件解析器未纳入此版。表格支持上述 n/k 或 ε CSV，不直接解析 SpectraRay 文件。
* Tauc-Lorentz 直接采用 pyElli 的 Kramers–Kronig 解析实部，与吸收虚部同时计算，不额外执行一次数值 KKR；Cody-Lorentz 使用 pyElli 的数值 KK 变换和有限波段插值。并非所有可选模型都保证 KKR 因果一致，例如经验折射率模型和任意表格数据；软件不自动对所有模型或组合执行 KK 修正，选型与频谱范围应由用户判断。
* Cauchy 的 n1/n2/k1/k2 使用 pyElli 的缩放约定；Sellmeier B 单位 µm²。Drude 以振子强度 A（eV²）和展宽 gamma（eV）表示，使用 pyElli 的零共振能 Lorentz 振子得到被动 Drude 形式 `-A/(E²+i gamma E)`；Drude-Lorentz 再加一个 Lorentz 振子。各模型的其余能量参数单位 eV，振子幅值采用 pyElli 约定。
* 为避免 Tauc-Lorentz 的非法区域，编辑的是 `E_minus_Eg > 0`、`C_over_E < 2`，实际 E = Eg + E_minus_Eg、C = E × C_over_E；Cody 的 Et = Eg + Et_minus_Eg。Cody-Lorentz 受 pyElli 插值范围限制，波长须在 50–10000 nm；Sellmeier 的共振点、Tauc 的带隙处等奇点必须避开测量波长和拟合范围。参数允许范围在界面及源码中定义。
* 非线性拟合依赖初值，可能存在局部极小值、参数相关性及多解；标准误差不等于系统误差。仅有光谱强度时 n、k 与厚度不一定可唯一辨识。应结合样品先验、不同光谱及独立测量验证，不能将拟合成功当作物理正确的证明。
