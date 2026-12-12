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

按终端提示在浏览器打开本地地址。此应用不依赖在线服务或材料数据库。正常安装从 PyPI 获取 pyElli 0.23.1，Studio 使用项目自带的扩展色散类；仓库中的 `pyElli-0.23.1.zip` 是增加了 EDR 和四种振子类的修改版 pyElli 源码归档，不是原样的上游归档。测试：`python -m pytest -q`。

## 使用

1. 在侧栏设置薄膜数量，界面按入射空气 → 薄膜 1 … 薄膜 N → 基底 → 空气排序。基底为非相干 **thick film**，厚度单位 **mm**；薄膜为相干 **thin film**，厚度单位 **nm**。
2. 每层通过“模型槽位数”和各槽位的 Models 选择模型，同一模型可重复使用，也可与不同模型组合；薄膜最多 6 项，基底最多 3 项。每个实例有独立参数和拟合开关；同一种模型的第二项起以 `#2`、`#3` 区分，例如 `Tauc-Lorentz#2.A`。各实例介电贡献相加，`eps_inf` 只加一次；**Gervais 是例外，同层 Gervais 因子先相乘并乘以 `eps_inf`**。模型组合需要按物理先验检查，不能将模型相加视为材料组分混合。设置初值、上下限并勾选需拟合的参数（包括厚度）。材料名称只是标签，同名层的参数互不绑定。
3. 选择波长和强度单位，上传任意一条或多条测量光谱：透射 T、薄膜侧正向反射 Rf、基底侧反向反射 Rb。分别设置每条光谱从对应空气侧入射的角度及非偏振、s 或 p 偏振，默认均为正入射非偏振；入射角为固定实验条件，不参与拟合。CSV/TXT/DAT 必须为两列波长和强度，支持逗号、分号或空白分隔；可有一行文本表头，也可用 `#` 注释。波长可为 nm 或 µm，强度可为 0–1 或 0–100%。光谱的波长网格可以不同。
4. 可选第一阶段：选定一层薄膜，设置厚度扫描范围、初值数和透明常数 n 的初值及范围（背景介电常数为 n²）。每个厚度种子都会独立优化该层 n 和厚度，其余层固定，选择 RMSE 最低的成功结果；结果自动写回该层的厚度和 `eps_inf = n²`。扫描范围须位于薄膜厚度上下限中。为避免背景重复，Cauchy、Cauchy custom、Cauchy Urbach 的 `n0` 及 Constant n 的 `n` 重置为 1，Polynomial 的 `e0` 重置为 0；其参数范围必须包含该值。其他参数保留。先选好或之后添加振子模型，再进行第二阶段；非零振子贡献会改变第一阶段的 n。第一阶段的透明近似不能描述吸收，仅作为初值，不保证找到全局最优。
5. 点击“开始联合拟合”，对勾选的参数进行第二阶段优化。成功结果自动写回表格，之后继续拟合或添加模型时会保留未更改槽位的拟合值，新振子使用自己的初值；检查拟合开关、上下限并继续拟合。同型号实例按在槽位中的出现顺序编号：更改前面的同型号槽位时，后面的未更改槽位重新编号但保留原来的参数；更改某个槽位的模型或移除末尾实例再加入时，该槽位使用默认值。修改输入后旧的拟合状态不再适用，但已写回的初值保留。残差以每个测量点的绝对强度差等权拼接，无插值和自动归一化；点数较多的光谱因而权重更高。
6. 在“查看材料”选择目标层，下载光学常数 CSV 或保存包含模型、参数与光学常数的材料 JSON。下次在目标层导入 JSON 并点击“应用导入材料”；该层色散参数默认固定，厚度属于样品而不是材料，导入时保留该层当前厚度及其拟合设置。其他层的拟合开关不变；若只需拟合该材料厚度，检查并固定其余层参数后加载新光谱拟合。材料文件没有对类似材料的普适性保证。

也可在目标层选择 `Tabulated n,k` 并上传 CSV（列名 `wavelength_nm,n,k`，或 `wavelength_nm,eps1,eps2`）；按波长线性插值 n 和 k，不外推。表格材料不能与其他模型组合，背景固定为 1，拟合时仅使用固定表格及厚度。保存的材料 JSON 中包含采样光学常数及原模型；导入 JSON 恢复原模型而非转成插值表。可使用导出的光学常数 CSV 作为独立表格导入。

## 颜色与色差

* “颜色与色差”分别显示 T、Rf、Rb 的测量和模型颜色；完成联合拟合后模型标为“拟合”，否则标为“当前模型（初值）”。未上传或数据不足的测量颜色不可用，不影响其他可计算的颜色。模型曲线使用各自角度与偏振；有完整测量时使用相同测量波长采样并与测量一起插值至 1 nm，以避免采样差异造成虚假色差；否则在 1 nm 网格计算模型。缺少测量约束的波段依赖模型外推，表格材料须覆盖采样波段。
* 采用 CIE D65 标准照明体和 CIE 1931 2° 标准观察者，照明谱乘以反射率或透射率，在 380–780 nm、1 nm 网格积分并以同一波段理想白归一化得到 XYZ，再计算 CIELAB。测量必须覆盖整个波段（包含边界），波段内以及跨越边界的相邻点间距不超过 20 nm，线性插值，不补齐或外推缺失数据；真实窄带结构仍需要更密集的采样。强度须为 0–1，不能用色块掩盖无效或超出物理范围的光谱。
* 完成拟合且测量、拟合颜色都可用时，给出 CIEDE2000 色差 ΔE00，以及拟合减测量的 ΔL*、Δa*、Δb*。a*–b* 图中 a* 正方向为红、负方向为绿；b* 正方向为黄、负方向为蓝，连线显示各对偏差。可下载 Lab、XYZ、色块及色差 CSV。
* 色块是基于 D65 的近似 sRGB，保留亮度，不对每条曲线单独归一化；超出 sRGB 色域时显示警告并仅对色块裁剪，不改变 Lab/ΔE00。屏幕色域、校准和观察条件影响实际呈现；透射色按 D65 光透射观察，并非在任意背景下的外观。

## 扩展 Drude（EDR）模型

在 Models 中选择 `Extended Drude (EDR)`，一个槽位计 1 项；同一层可重复选用，也可与其他振子组合。模型返回自由载流子介电贡献 χ，不包含背景项，Studio 与其他模型一样统一添加 `eps_inf`。

图片中的波数形式按 `E = hcν̃/e` 转成能量形式（ν̃ 为 cm⁻¹ 时 `E[eV] = 1.239841984×10⁻⁴ ν̃[cm⁻¹]`，波长输入仍为 nm）：

```text
χ(E) = -Ep² / (E² + i E Γ(E))
Γ(E) = γlow + (γhigh - γlow)/π × [atan((E - Ec)/W) + π/2]
```

| 参数 | 含义 | 单位 | 默认值 |
|---|---|---|---|
| `plasma_eV` | 等离子体能量 Ep，**不是 Ep²** | eV | 1.5 |
| `gamma_low_eV` | 过渡函数的低端渐近阻尼 γlow | eV | 0.1 |
| `gamma_high_eV` | 高端渐近阻尼 γhigh | eV | 0.4 |
| `crossover_eV` | 过渡中心 Ec | eV | 1.0 |
| `width_eV` | 过渡宽度参数 W，**不是半高全宽** | eV | 0.4 |

Ep 和 Ec 可为零，两个阻尼及 W 必须大于零。两端阻尼相等时退化为普通 Drude，且对应 Studio `Drude.A = Ep²`、`Drude.gamma = γlow`。这里 `Ep = ℏωp/e`（eV）；若 n 以 m⁻³、有效质量 m* 以 kg 表示，`ωp² = n e²/(ε₀m*)`（rad²/s²）。仅凭 Ep 不能分别确定 n 和 m*。

该实现**按图片原式**将实数频率依赖阻尼直接代入 Drude 分母，未添加与频率依赖阻尼相配的色散修正，也未额外做 KK 变换，因此不保证 Kramers–Kronig 因果一致；尤其在宽波段或外推时应独立验证。五个参数可能高度相关，建议结合红外/太赫兹数据和先验限制，不应仅凭可见光拟合断言直流电学性质。

### 独立 pyElli 使用

项目源码 `optifit/dispersions/` 包含 EDR、Brendel–Bormann、Fano、Critical Point 和 Gervais 五个独立的 pyElli `Dispersion` 子类，Studio 直接使用这些文件，无需修改已安装的 pyElli。项目附带的 `pyElli-0.23.1.zip` 在 `pyElli-0.23.1/src/elli/dispersions/` 包含相同文件并在该目录的 `__init__.py` 中导出类。若要在独立 pyElli 环境中使用，解压该归档，在虚拟环境中安装解压出的源码：

```bash
unzip pyElli-0.23.1.zip
python -m pip install ./pyElli-0.23.1
```

源码以外的已安装 pyElli 不会自动被修改；也可将需要的单文件复制到自己现有 pyElli 源码的 `src/elli/dispersions/` 后重新安装。使用修改版归档时，支持 `elli.ExtendedDrude`、`from elli.dispersions import ExtendedDrude` 或以下显式导入：

```python
from elli.dispersions.extended_drude import ExtendedDrude

edr = ExtendedDrude(plasma_eV=1.5, gamma_low_eV=0.1, gamma_high_eV=0.4,
                    crossover_eV=1.0, width_eV=0.4)
epsilon = (edr + 4.0).get_dielectric([400.0, 800.0])  # wavelengths in nm
sigma_dc = edr.dc_conductivity()  # S/m
```

在 OptiFit 项目中也可直接用 `from optifit.dispersions.extended_drude import ExtendedDrude`，不需要复制文件。

## 新增色散振子（eV）

在 Models 菜单中选择 `Brendel-Bormann`、`Fano`、`Critical Point` 或 `Gervais`。每槽位计 1 项，支持同一层重复使用和独立拟合；每个模型是下述**明确约定的一种形式**，不保证与 CODE 或其他软件同名参数逐项兼容。所有输入波长为 nm，后缀 `_eV` 为 eV、`A_eV2` 为 eV²；仅能量参数使用波数转换 `E[eV] = 1.239841984×10⁻⁴ ν̃[cm⁻¹]`，不能对无量纲参数套用。每个类不包含背景 ε∞。

* **Brendel–Bormann**：`A_eV2` 是 Lorentz 分子，`E0_eV` 是高斯分布的中心，`gamma_eV > 0` 是每个 Lorentz 振子的阻尼，`sigma_eV ≥ 0` 是分布的**标准差**而非半高宽。精确定义为 `χ(E)=∫g(x;E0,σ) A/(x²−E²−iγE) dx`，积分范围 −∞ 到 +∞、g 已归一化。数值实现用 Faddeeva 函数，σ=0 采用 Lorentz 极限；对于 Gaussian 分布接近零频的权重，低频可能呈非整数幂奇异但 `lim E·ε₂=0`。与 CODE 的具体宽度、归一化及积分约定可能不同。
* **Fano**：定义 `χ(E)=A[(q²−1)+2iqE/E0]/[(q²+1)(E0²−E²−iγE)]`。`A_eV2≥0`、`E0_eV>0`、`gamma_eV>0`；`q` 为无量纲不对称参数，绝对值很大时趋于 Lorentz。此式是带实时间共轭对称性的复介电 Fano-like 形式；共振附近表现为减去背景的 Fano 型峰谷，不等同于将 `(q+ξ)²/(1+ξ²)` 直接作为 ε₂，也不承诺与其他软件 q 的正负号或定义一致。单项 ε₂ 可以为负，需组合实际的连续背景并检查**总**被动性，不能为拟合强行裁剪。
* **Critical Point**：`dimension` 为固定整数 0/1/2/3，分别表示 0D/1D/2D/3D；必须手动选择，不能连续拟合。`E0_eV` 是临界点能量，`gamma_eV>0` 是展宽，`phase_rad` 为相位，`A` 是按 1 eV 能量参考定义的无量纲系数。设 `z±=(E0±E±iγ)/(1 eV)`、`W=bandwidth_eV/(1 eV)`，实现 `χ=A[e^{iφ}f(z−)+e^{−iφ}f(z+)]`，其中 `f(z)` 分别为 `1/z`、`z^(-1/2)`、`−log[z/(z+W)]`、`sqrt(z+W)−sqrt(z)`；复数主分支。2D/3D 有限带宽项使高频衰减，`bandwidth_eV>0`；0D/1D 不使用该参数，不能勾选其拟合。该模型是一种带负频镜像和高能截断的 CP 参数化，不是所有 Adachi/CP 模型或具体 CODE 格式的等价替代。相位与其他项组合仍需检查总 ε₂。
* **Gervais**：每项 `F=(LO²−E²−iγLO E)/(TO²−E²−iγTO E)`；`TO_eV>0`、`LO_minus_TO_eV≥0`，实际 LO 为两者之和，`gamma_TO_eV` 与 `gamma_LO_eV` 均大于零且独立。同层总响应固定为 `ε = ε∞ × ∏Fj + Σχ其他`，不是对因子逐项相加；其他振子包括 Drude 自由载流子项，**并未建模声子–自由载流子耦合**。单独在 pyElli 中 `Gervais(...).get_dielectric(...)` 返回 `F−1`，需按此规则组合。LO/TO 阻尼不相等或多个因子相乘时可能产生负 ε₂；软件会拒绝当前计算波长上的非被动结果，但这不是全频被动性证明。

示例：`from elli.dispersions import BrendelBormann, Fano, CriticalPoint, Gervais`（先安装上述修改版源码归档）；或从 `optifit.dispersions` 下各模块直接导入。`BrendelBormann`、`Fano`、`CriticalPoint` 返回 χ，需另加背景；`Gervais` 返回 F−1。

## 薄膜直流电导率与方阻

* 表格按每个薄膜分别显示，使用当前参数；拟合尚未成功或输入改变时会标为当前模型初值。支持 `Drude`、`Drude-Lorentz` 的 Drude 项、`Extended Drude (EDR)`，以及 `Drude energy (pyElli)`、`Drude resistivity (pyElli)`；多个项（包括重复模型）的自由载流子直流电导率相加。没有这些模型时显示“不可计算”，不把缺少自由载流子模型解释为零电导。基底不列入该表。
* 对 A 为 eV²、γ 为 eV 的 Drude 参数，`σ₀ = ε₀ (e/ℏ) A/γ`（S/m，e 为基本电荷），从 `σ₁(ω)=ε₀ωε₂(ω)` 的零频极限得到。`rho_opt` 的单位为 Ω·cm，故 `σ₀ = 100/rho_opt`（S/m）。S/cm 为 S/m 除以 100；只对均匀薄膜主体估算 `R□ = 1/(σ₀ d)`，其中 d 以 m 代入，结果为 Ω/□；若 Drude 强度全为零，则 σ₀=0、R□=∞。
* EDR 的公式是 `σ₀ = ε₀(e/ℏ) Ep²/Γ(0)`（S/m），其中 `Γ(0) = γlow + (γhigh−γlow)/π × [atan(−Ec/W)+π/2]`，单位 eV。**Γ(0) 通常不等于 γlow**；界面显示实际零频阻尼。Ep=0 时该项电导率为 0。EDR 的结果继承上述 KK 和零频外推限制。
* 本项目上述四个束缚振子的 `lim E→0 E·Im(χ)` 均为零；它们与支持的 Drude/EDR 项组合时不会额外增加直流载流子项。只选这些模型时仍显示“不可计算”，不把缺少输运模型当作实测零电导。Fano 的连续背景必须另建模型；Gervais 的乘积只作用于 ε∞，不包括声子–自由载流子耦合，电学表会提示这些限制。
* 其他模型不是自动具有可识别的直流输运参数。有限共振频率的 Lorentz、Gaussian 或带隙大于零的 Tauc–Lorentz 项在上述零频关系下不贡献有限直流电导；Cauchy、Sellmeier 等的经验响应也不能独立证明直流绝缘。`Cody-Lorentz` 的 pyElli 实部计算仅在 50–10000 nm 内定义，不能可靠外推至零频；`Tanguy` 或非零 IR 极点也不能在本模块中可靠确定全部直流贡献。与 Drude 同时使用时，表格只提供 Drude 分量及其单独等效方阻，总电导与总方阻显示“不可计算”，因为部分方阻的倒数并非总方阻。
* pyElli 原生 `Drude energy` 和 `Drude resistivity` 的虚部具有上述零频极限，但其 ε₁ 符号不同于本软件物理 Drude，可能不满足同一被动 KK 响应；结果附警告，推荐使用 `Drude` / `Drude-Lorentz` 并独立验证。软件使用固定 ε₀，不更改光学拟合本身。
* 方阻只采用主体 `thickness`，不包括 EMA 粗糙层、基底或其他薄膜。厚度分布非零时该值是按截断前位置参数 d 算出的标称均匀膜方阻，不能代表实际非均匀膜的有效方阻；横向连通性、晶界及各层接触可能改变四探针结果。这里没有拟合参数不确定度传播。光谱远离低频时 A 和 γ 常相关且零频外推不可靠，应结合太赫兹/红外、四探针或霍尔测试验证。
* 其他可用于输运分析的例子包括有局域/回散射修正的 Drude–Smith、多载流子 Drude，以及依据具体网络和组分建立的有效介质/渗流模型；能否得到直流电导取决于模型低频极限及适用条件，不能由名称或可见光拟合本身保证。当前软件未实现 Drude–Smith 或电学网络拟合。

## 粗糙度与厚度分布

* 薄膜参数表的 `roughness_nm` 是每层上表面附加的粗糙层厚度，默认 0，可勾选拟合；它不从 `thickness` 中扣除。粗糙层使用 pyElli Bruggeman EMA，薄膜与空隙各占 50%，放在该层朝入射薄膜侧的上方；埋藏界面也使用空隙近似，而不是与上层材料混合。它不是直接测量的 RMS 粗糙度，也不模拟漫散射。
* `thickness_sigma_nm` 为薄膜厚度分布的标准差参数，默认 0。一次仅能设置或拟合一层的非零标准差；若要拟合，初值须大于 0。对正厚度截断的正态分布做非相干强度平均：`thickness` 是截断前的正态位置参数，`thickness_sigma_nm` 是截断前的标准差，截断后实际平均厚度和标准差可能不同；粗糙层厚度固定，其他层厚度固定。自适应积分到 256 节点，如未收敛则明确报错，计算量可能显著增加。
* 基底不支持粗糙层和厚度分布参数，二者必须固定为 0。第一阶段扫描被选薄膜时使用透明、均匀、无粗糙层近似；其他层以其当前参数固定计算。结果将厚度和背景写回，第二阶段再使用各层设置的粗糙度和分布参数。
* 点击“计算影响因素对比”，在当前参数固定时分别关闭所有粗糙层、关闭厚度分布、将角度置零，比较每条测量光谱模型变化 RMS 与测量 RMSE。对照并未重新拟合，仅用于敏感性观察；参数之间可能高度相关，因此变化大小不是单个因素的唯一因果贡献。角度、偏振误设，仪器分辨率、散射、基底吸收和噪声也可能被误归因于粗糙度或厚度分布。
* 材料 JSON 同时记录保存时的样品几何参数，但导入到目标层时保留目标层的厚度、粗糙度和厚度分布设置；旧版 JSON 缺失的新参数默认为零。导出的光谱 CSV 含每条曲线的角度和偏振。

输入示例（选择 nm 和 fraction）：

```csv
wavelength,T
400,0.85
500,0.88
600,0.90
```

## 模型及计算约定

* 支持各向同性、空气两侧和光束角度固定的平行层；薄膜局部按相干传输矩阵计算，厚基底用非相干多次反射级数。斜入射使用 Snell 定律分别计算 s/p 强度，非偏振为最终 s/p 强度平均；目前斜入射仅支持透明、可传播的基底，吸收性基底会明确报错。正入射吸收性基底沿用行波功率归一化近似，强吸收和界面附近的干涉效应需独立验证。不支持相干基底条纹、漫散射、角度展宽或各向异性。
* 除 Gervais 因子按上文相乘外，选中的色散贡献在介电函数中相加，统一加一次 `eps_inf`（默认 1）。Cauchy 的 `n+ik` 先平方再减 1；Sellmeier 和 Lorentz 模型贡献减去自身常数背景 1；Tauc/Cody 直接相加。`n+ik = sqrt(eps1+i eps2)`，限制被动介质。组合模型可能过参数化，须根据物理知识约束参数并检验结果。
* 新增 Constant n、Cauchy custom、Cauchy Urbach、Gaussian、Lorentz energy、Lorentz wavelength、Poles、Polynomial、Sellmeier custom、Drude energy (pyElli)、Drude resistivity (pyElli)、Tanguy；参数及计算对应 pyElli 0.23.1。每个槽位对应一个独立的 pyElli 模型实例；为限制复合项数，Drude-Lorentz（Drude 与 Lorentz）、Poles（IR 与 UV 极点）、Tanguy（激子与背景极点）各计 2 项，其余每槽位计 1 项，表格只可单独使用。这是软件计数约定，并非所有模型都是真正的单个振子。旧版无重复模型材料 JSON 可直接导入；超过目标层上限的材料会被拒绝。
* `tau_fs` 为散射时间 fs，传给 pyElli 时乘 10⁻¹⁵ 秒。Constant n、Cauchy custom、Cauchy Urbach 的折射率先平方并减 1，Lorentz、Tanguy 减 1，其余直接相加。Polynomial 含自身 `e0`，与 `eps_inf` 会叠加，建议只拟合其中一个。`Drude energy (pyElli)` 和 `Drude resistivity (pyElli)` 原样使用 pyElli 公式，与原有物理 Drude 的实部符号不同，请按需要选择。波长相关参数单位参见 pyElli 文档；极点及特殊参数可能引发数值奇异，须避开数据波段。
* 图片中的 `base_dispersion`、`__init__` 不是模型；自定义公式、椭偏伪介电函数及 SpectraRay 专用文件解析器未纳入此版。表格支持上述 n/k 或 ε CSV，不直接解析 SpectraRay 文件。
* Tauc-Lorentz 直接采用 pyElli 的 Kramers–Kronig 解析实部，与吸收虚部同时计算，不额外执行一次数值 KKR；Cody-Lorentz 使用 pyElli 的数值 KK 变换和有限波段插值。并非所有可选模型都保证 KKR 因果一致，例如经验折射率模型和任意表格数据；软件不自动对所有模型或组合执行 KK 修正，选型与频谱范围应由用户判断。
* Cauchy 的 n1/n2/k1/k2 使用 pyElli 的缩放约定；Sellmeier B 单位 µm²。Drude 以振子强度 A（eV²）和展宽 gamma（eV）表示，使用 pyElli 的零共振能 Lorentz 振子得到被动 Drude 形式 `-A/(E²+i gamma E)`；Drude-Lorentz 再加一个 Lorentz 振子。各模型的其余能量参数单位 eV，振子幅值采用 pyElli 约定。
* 为避免 Tauc-Lorentz 的非法区域，编辑的是 `E_minus_Eg > 0`、`C_over_E < 2`，实际 E = Eg + E_minus_Eg、C = E × C_over_E；Cody 的 Et = Eg + Et_minus_Eg。Cody-Lorentz 受 pyElli 插值范围限制，波长须在 50–10000 nm；Sellmeier 的共振点、Tauc 的带隙处等奇点必须避开测量波长和拟合范围。参数允许范围在界面及源码中定义。
* 非线性拟合依赖初值，可能存在局部极小值、参数相关性及多解；标准误差不等于系统误差。仅有光谱强度时 n、k 与厚度不一定可唯一辨识。应结合样品先验、不同光谱及独立测量验证，不能将拟合成功当作物理正确的证明。

### 模型与 Kramers–Kronig（KK）关系

以下分类针对 **OptiFit Studio 当前菜单**所调用的 pyElli 0.23.1 实现，以及本项目添加的 EDR；不是对 pyElli 全部 API 或任意拟合参数的认证。使用 `ε = ε₁ + iε₂` 约定。KK 是关于**全频率**的因果关系，通常需扣除实数高频背景 `ε∞`、以主值积分处理奇点；直流导电项和无阻尼极点还要正确处理零频奇点或极限。仅检查测量波段、ε₂ ≥ 0、拟合优度或某些点的数值一致，都不能证明全频 KK 成立。以下“严格”指理想公式在所述条件下的数学性质，不是实际材料、全部参数或浮点结果的保证。

| 分类 | Studio 模型 | 条件与原因 |
|---|---|---|
| 严格：条件成立时 | `Lorentz energy`、`Lorentz wavelength` | pyElli 对应有限阻尼 Lorentz 响应；正共振位置、正展宽、非负强度及正确的频率变量下，理想响应是 KK 一致的。极点和数值精度仍需注意。 |
| 严格：条件成立时 | `Drude`、`Drude-Lorentz` | Studio 的 `Drude` 是零共振能的物理 Lorentz 项，`Drude-Lorentz` 是该项与有限共振 Lorentz 项之和；阻尼为正，处理 DC 零频奇点并单独计入背景。这里的 `Drude` **不是**下面的 pyElli 原生 `DrudeEnergy`。 |
| 严格：条件成立时 | `Gaussian` | pyElli 以正、负能量镜像高斯构造虚部，实部使用对应的 Dawson 函数解析表达式；宽度为正，整体包含镜像项与高频背景时成立。 |
| 严格：条件成立时 | `Tauc-Lorentz` | pyElli 使用吸收虚部及其 KK 解析实部；需满足 `Eg > 0`、共振能 `E₀ > Eg`、`0 < C < 2E₀` 等模型条件。`E = Eg` 及极限附近的日志项/消减可能导致数值不稳定；当前参数上限不是所有数值点都安全的保证。 |
| 严格：条件成立时 | `Brendel-Bormann` | 本实现是正阻尼 Lorentz 响应的非负、全实轴高斯权重积分；σ=0 退化为 Lorentz。低频极限与数值精度需单独处理；不等于任意软件的近似公式。 |
| 严格：条件成立时 | `Fano`、`Critical Point` | 本项目明确的复响应包含频率镜像、阻尼极点/分支及衰减的高频形式；在参数有效且使用上述分支时是因果 KK 对。**因果不等于被动**，相位或 Fano 分量可能需要连续背景来保证总 ε₂≥0。 |
| 严格：条件成立时 | `Gervais` | 正 TO 阻尼使因子极点位于稳定半平面，适当扣除高频背景后可满足 KK；LO/TO 阻尼独立时因果性不保证被动，乘积与外加项也必须检查总响应。 |
| 理想化：条件成立时 | `Constant n`，以及单独的实常数 `eps_inf` / pyElli `EpsilonInf` | 频率无关的**实数** n 或 ε 可视为瞬时常数背景；扣除该背景后色散部分为零。它只是理想化背景或有限带宽近似，不能证明真实材料全频无吸收。 |
| 工程近似 | `Cody-Lorentz` | pyElli 先由 ε₂ 数值计算 ε₁，但积分只使用 50–10000 nm 的 1000 点网格并插值；截断和离散误差、尤其边界附近，不能保证很小，更不是全频精确 KK。 |
| 工程近似 | `Sellmeier`、`Poles` | 透明窗口或带外极点近似；标准 Sellmeier 在特定参数下可对应无阻尼 Lorentz 的理想极限，但实轴极点的吸收需以极限/广义函数处理。`Poles` 的 IR 项不能简单作为被动自由载流子响应；不能按普通有限函数宣称全频严格成立。 |
| 工程近似 | `Cauchy`、`Cauchy custom`、`Cauchy Urbach` | 经验折射率/吸收表达式，通常仅用于指定光谱区间；实部与虚部未整体按全频 KK 强制联立。低损耗透明窗口中可近似使用，外推不保证。 |
| 不能保证 | `Extended Drude (EDR)` | 图片中的频率依赖实阻尼直接代入 Drude 分母，未补偿相应色散，也未做 KK 修正；仅当两端阻尼相等并退化为普通 Drude 等特殊情形时可用相应理想模型判断。 |
| 不能保证 | `Drude energy (pyElli)`、`Drude resistivity (pyElli)` | 此版本原生公式的 ε₁ 符号与本项目物理 Drude 不同，而 ε₂ 同号；对通常的被动 Drude 约定不能作为 KK 一致的实现。 |
| 不能保证 | `Polynomial`、`Sellmeier custom` | 任意幂次及系数组合没有强制满足解析性、高频渐近条件和实/虚部关系；某些特殊参数可退化为更受约束的形式，但默认不能据此推断。 |
| 不能保证 | `Tanguy` | 模型具有解析物理背景，但 pyElli 此实现允许的参数、分支及无阻尼背景极点未在此逐一验证；此处“不能保证”表示未认证，并非证明模型必然违反 KK。 |
| 不能保证 | `Tabulated n,k` | 有限范围 n、k 分别插值，不自动执行 KK 检查或补齐带外响应；即便原数据因果一致，插值结果也未必严格满足。 |

pyElli 中未列入 Studio 菜单的 `Formula` / `FormulaIndex`、表格变体及 `PseudoDielectricFunction` 的 KK 性质取决于用户公式、数据及物理假设，也不能由名称保证；`EpsilonInf` 仅指实数常数背景。除 Gervais 因子按上文相乘外，不同槽位的介电贡献线性相加：只有各项与背景在相同约定下都满足所需条件，才可据线性性推断总和满足；Gervais 乘积的总响应须另行核查，混入未保证的模型后也不能自动推断。光学模型、参数范围或 pyElli 版本变化时应重新核查，必要时结合更宽谱段、带外外推假设及独立 KK 积分验证。

核查依据：本项目 `optifit/engine.py` 和 `optifit/dispersions/extended_drude.py`，以及随附 pyElli 源码 `src/elli/dispersions/` 中相应模型和 `src/elli/kkr/`。该分类是对上述实现的工程说明，不是 pyElli 上游对所有参数的保证。

### 不同材料的常用模型选择

| 材料/现象 | 可考虑的模型 | 使用前提 |
|---|---|---|
| 半导体、半导体氧化物 | Tauc-Lorentz、Cody-Lorentz、Critical Point、Gaussian/Lorentz；有激子时 Tanguy | 带隙、跃迁维度与相位须依据数据/先验选取；薄膜自由载流子明显时可另加 Drude/EDR。 |
| 金属、透明导电膜 | Drude、Drude-Lorentz、Brendel-Bormann；频率相关散射可审慎使用 EDR | 红外/太赫兹更有助于约束零频外推；金属带间跃迁可另加 Lorentz/Gaussian/CP。 |
| 有机物、染料和分子薄膜 | Gaussian、Lorentz、Brendel-Bormann、Fano（存在干涉时） | 区分非均匀展宽、分子振动和背景；单凭峰形不能证明 Fano 机理。 |
| 非晶材料、非晶氧化物 | Tauc-Lorentz、Cody-Lorentz、Gaussian、Brendel-Bormann、Cauchy Urbach | 带隙和无序展宽受材料与测量范围影响；透明窗口可用 Cauchy/Sellmeier 近似。 |
| 极性晶体的红外光学声子 | Lorentz、Gervais；展宽分布显著时 Brendel-Bormann | Gervais 的 TO/LO 因子和阻尼须符合模式及被动性；必要时考虑声子–载流子耦合。 |

上表是起始选型，不是材料到模型的唯一映射；应依据测量谱段、独立数据、参数相关性和 KK/被动性检查确定。
