# pHES：恒温平衡浓度曲线求解器

pHES 是一个小型 Python 包，用于求解水溶液与纯相平衡。程序先按有限的 `initial_amounts` 求解不额外投料的**闭合零投料平衡**，其原点坐标为 $x_0 = -\log_{10}([S])$，其中 $S$ 是任意已声明水溶液物种（`H⁺` 对应 pH，`OH⁻` 对应 pOH）。随后从 $x_0$ 按网格向两侧推进：坐标更小用 `decrease` 侧，更大用 `increase` 侧；每个状态最多加入一种显式声明的中性试剂。未配置任何试剂时，结果只包含闭合点。结果给出水溶液组成、有限相剩余量或耗尽状态、足量相状态，并可用 Matplotlib 绘制浓度–`pX` 曲线。

## 环境与安装

需要 **Python 3.15 或更高版本**和 [Poetry](https://python-poetry.org/)；依赖为 NumPy、SciPy、Matplotlib 和 pyjson5，版本范围见 `pyproject.toml`。在仓库根目录执行：

```powershell
poetry install
```

## 快速开始

```powershell
# 二元酸，显式 HCl/NaOH 调节剂，并用竖线标出闭合平衡
poetry run python -m pHES examples/H2A.json5
# 有限碳酸钙固体，相态随 pH 变化
poetry run python -m pHES examples/CaCO3.json5
# 以 pOH 为自变量
poetry run python -m pHES examples/H2A_pOH.json5
poetry run python -m pHES --help
```

命令行只显示图形，不保存图片。`examples/H2A.json5` 的闭合平衡约为 pH 3.69；`H2A_pOH.json5` 中使 pOH 减小的 `NaOH` 放在 `decrease` 侧，`HCl` 放在 `increase` 侧。

## 输入文件

输入为 UTF-8 JSON5，支持注释与尾随逗号。根对象必须包含 `species`、`reactions`、`phases`、`initial_amounts` 和 `independent_variable`，可选 `adjusters`、`display_species`、`mark_initial`；其他字段抛出错误。

```json5
{
  "species": {
    "H⁺": { "charge": 1 },
    "OH⁻": { "charge": -1 },
    "H₂A": { "charge": 0 },
    "HA⁻": { "charge": -1 },
    "A²⁻": { "charge": -2 },
    "Cl⁻": { "charge": -1 },
    "Na⁺": { "charge": 1 },
  },
  "reactions": [
    { "k": 4.2e-7, "nu": { "H₂A": -1, "H⁺": 1, "HA⁻": 1 } },
    { "k": 5.6e-11, "nu": { "HA⁻": -1, "H⁺": 1, "A²⁻": 1 } },
  ],
  "phases": {
    "water": {
      "k": 1.0e-14,
      "nu": { "water": -1, "H⁺": 1, "OH⁻": 1 },
    },
  },
  "initial_amounts": {
    "H₂A": 0.1,
    "Cl⁻": 0.001,
    "Na⁺": 0.001,
    "water": "inf",
  },
  "adjusters": {
    "decrease": {
      "name": "HCl",
      "additions": { "H⁺": 1, "Cl⁻": 1 },
    },
    "increase": {
      "name": "NaOH",
      "additions": { "Na⁺": 1, "OH⁻": 1 },
    },
  },
  "display_species": ["H₂A", "HA⁻", "A²⁻"],
  "mark_initial": true,
  "independent_variable": {
    "species": "H⁺",
    "label": "pH",
    "grid": [0.0, 14.0, 0.1],
  },
}
```

### 字段

| 字段 | 类型 | 说明 |
| --- | --- | --- |
| `species` | 对象 | 水溶液物种；每个值只含整数 `charge`。 |
| `reactions` | 数组 | 匿名均相反应列表；每个元素只含 `{k, nu}`，`k` 为正浮点数，`nu` 为整数化学计量数（生成物为正、反应物为负）。不能引用纯相。 |
| `phases` | 对象 | 纯相；值为 `{k, nu}`，`nu` 是该相的溶解反应。 |
| `initial_amounts` | 对象 | 每升溶液的初始物质的量；键为已声明物种或相名，值为有限非负浮点数，或仅用于纯相的 `"inf"`。 |
| `adjusters` | 对象（可选） | 显式调节剂，只能含 `decrease`、`increase` 两侧；省略或 `{}` 表示不配置。 |
| `display_species` | 数组（可选） | 仅用于绘图的水溶液物种子集；非空、无重复，按列出顺序绘制。 |
| `mark_initial` | 布尔值（可选） | 是否额外绘制闭合坐标的竖直虚线；默认 `false`。必须为 JSON 布尔值。 |
| `independent_variable` | 对象 | 自变量；只含 `species`、`grid`，可选 `label`。 |

`species` 与 `phases` 共享命名空间，名称不能冲突。物种名、相名与 `initial_amounts` 的键必须完全匹配；每个纯相都必须在 `initial_amounts` 中出现，`0.0` 表示初始没有该相。

`reactions` 是按数组顺序处理的无名称列表，不接受旧的对象写法或元素内的 `name` 字段；数组顺序也用于守恒矩阵的行顺序。反应相关的输入错误按一基序号定位，例如 `Reaction #1` 表示数组中的第一条反应。

所有标量按 JSON 实际类型严格检查：整数字段必须是 `int`，浮点字段必须是 `float`（例如 `0.1` 而非 `1`），布尔值不能当数字；`k`、初始量和 `grid` 必须有限。

`display_species` 只影响绘图，不改变求解和结果：未列出的物种仍参与求解，`EquilibriumState.concentrations` 始终含全部水溶液物种。省略时显示全部已声明水溶液物种，纯相不能列入。

`mark_initial` 只控制是否多画一条竖线，闭合平衡本身总会计算并作为结果点返回。

### 调节剂

`adjusters` 的每一侧必须恰好包含 `name` 和 `additions`：

- `name` 是非空字符串，仅用于结果与诊断；两侧名称不能重复。名称可以与其他物种或相相同。
- `additions` 是非空对象，键必须是已声明的**水溶液物种**（不能是纯相），值是严格正整数，表示每单位剂量投入的化学计量数。每单位剂量的总电荷必须为零，缺失的反离子不会自动补充。
- 方向只由目标坐标与 $x_0$ 的大小关系决定，不从物种名或试剂名推断酸碱性。每侧至多一款试剂；任意非闭合状态只加入对应一侧的试剂。
- 结果的 `adjuster` 是该侧试剂的 `name`，`dose` 是每升溶液的剂量；闭合点的 `adjuster` 为 `None`、`dose` 为 `0.0`。

例如只配置使 pH 减小的 HCl：

```json5
"adjusters": {
  "decrease": { "name": "HCl", "additions": { "H⁺": 1, "Cl⁻": 1 } },
},
```

### 初始投入

`initial_amounts` 记录加了什么、加了多少，不是平衡剩余量，也不是分元素给出的总量。

- 已溶解物质按物种名记录，未列出的水溶液物种初始量为零。任何已声明水溶液物种都可以有有限初始量，包括自变量物种；这些有限初始量都进入闭合平衡以及后续状态的总物料。
- 有限纯相按相名记录，数值是初始纯相量除以溶液体积；每个已声明纯相都必须出现。
- 字符串 `"inf"` 只能用于纯相，表示始终足量的储库，不是很大的数值。所有 `"inf"` 相都按足量相处理，数量不限。
- 试剂投入只由 `adjusters[side].additions` 声明，不写入 `initial_amounts`。

例如只加有限 AgCl 固体写 `"AgCl(s)": 0.010`；同时加入可溶 NaCl 时再写 `"Cl-": 0.020`、`"Na+": 0.020`。电荷校验要求这些初始投入整体电中性，缺失的反离子是错误。

### 纯相与溶解反应

每个纯相只有一个溶解反应：该相自身的化学计量数必须恰好为 `-1`，其余参与者必须是水溶液物种，且至少有一个水溶液物种。纯相不能出现在均相反应或其他相的溶解反应中。纯相的化学式由其溶解反应自动推出；均相反应也可以使用任意已声明水溶液物种，守恒关系由全部均相反应和相溶解反应共同决定。

水的电离可写成一个初始量为 `"inf"` 的足量相，例如 $\mathrm{H_2O} \rightleftharpoons \mathrm{H^+} + \mathrm{OH^-}$，由该相的 `k` 给出水的离子积；没有 `Kw` 输入字段，也没有内置的 $[\mathrm{H^+}] = 10^{-\mathrm{pH}}$ 或隐含水相。

### 自变量与网格

`independent_variable.species` 可以是任意已声明的**水溶液物种**，坐标始终是 $-\log_{10}$ 该物种的浓度。`label` 省略时，`H⁺` 为 `pH`，`OH⁻` 为 `pOH`，其他物种为 `p` 加物种名；`label` 只影响坐标轴名称和错误信息，不改变模型。

`grid` 是 `[最小值, 最大值, 步长]`，三个值必须有限、最小值不大于最大值、步长为正。取点数为 $\lfloor(\mathrm{max}-\mathrm{min})/\mathrm{step}+10^{-9}\rfloor+1$，最多 10,000 个，超限在求解前拒绝；只有最大值恰好落在步长上时才包含最大值。

闭合坐标 $x_0$ 总是结果点，即使它不在网格内、位于网格两端之外或网格只覆盖一侧。网格点中与 $x_0$ 在相对容差 $10^{-9}$ 内相同的坐标不重复返回。其余网格点按相对 $x_0$ 的位置分到两侧，从靠近 $x_0$ 的点向外尝试。

## 计算模型

### 闭合点、目标坐标与显式剂量

设 `independent_variable.species` 为 $S$。程序先用原始有限 `initial_amounts` 求解**闭合零投料平衡**：不额外加试剂，不固定任何水溶液物种，$S$ 也是未知量。只有足量相的化学式方向开放。令该状态的 $[S]$ 为 $[S]_0$，则

$$
x_0 = -\log_{10} [S]_0 .
$$

闭合状态总是返回，键为实际求得的 $x_0$；其 `adjuster = None`、`dose = 0.0`。

对目标坐标 $x \ne x_0$，按 $x < x_0$（`decrease` 侧）或 $x > x_0$（`increase` 侧）选择唯一一侧，且只允许使用该侧试剂：

- 固定 $[S] = 10^{-x}$。$S$ 从数值未知量中移除，但其化学式方向**保留**在守恒空间中，其浓度作为已知项进入质量作用、饱和和物料衡算。
- 设该侧单位剂量投入向量为 $a_d$（由 `additions` 给出），剂量为 $t \ge 0$。平衡满足

  $$
  P^\mathsf{T} m = P^\mathsf{T}(m_0 + t a_d),
  $$

  其中 $P$ 是只投影掉足量相方向后的守恒矩阵，$m_0$ 是原始有限初始投入，$m$ 是当前水溶液浓度与当前存在的有限相剩余量组成的向量。同时满足均相质量作用、足量相饱和与有限相互补条件。
- $x = x_0$ 直接返回闭合状态。

输入的有限初始投入、所有反应和每单位试剂都电荷一致，而 $S$ 的守恒方向保留，因此电中性作为推断出的守恒关系随物料衡算自动成立，不额外添加重复的电中性方程。

若某侧未配置试剂，该侧没有结果点。配置了试剂时，从靠近 $x_0$ 的网格点向外依次尝试：

- 得到满足全部等式、饱和不等式、有限相非负性且 $t > 0$ 的状态时，接受并继续。
- 能确认所需剂量为负（相同方程和相态规则下存在负剂量解），或能确认不存在满足 $t \ge 0$ 的物理平衡时，在该侧最后一个可达点停下，不尝试更远点，也不改用另一侧试剂。
- 未配置试剂、确认的负剂量和确认的不可达是正常边界，`solve()` 静默截断；结构错误、输入错误以及没有边界证据的数值失败仍抛出异常。

`solve_at()` 不做静默截断：目标为 $x_0$ 时返回闭合状态；对应侧未配置、目标不可达或需要负剂量时抛出 `ValueError`；没有边界证据的求解失败抛出 `RuntimeError`。它不会在不可达时返回 $x_0$。

### 守恒关系与物料衡算

把全部均相反应和全部纯相溶解反应写成化学计量矩阵 $S$（行是反应，列是已声明物种或相）。其右零空间的一组基就是化学式矩阵 $N$，即守恒关系；守恒关系完全由反应推断，输入不需要组分表。足量相可以自由取得或交出物料，所以其化学式方向是开放方向。求解器从守恒空间中只扣除这些开放方向的张成空间，得到 $P$；多个足量相共享的方向只扣除一次。

对闭合状态，有限库存为 $B = P^\mathsf{T}m_0$，要求 $P^\mathsf{T}m = B$；对显式调节剂状态，要求 $P^\mathsf{T}m = P^\mathsf{T}(m_0 + t a_d)$。$m_0$ 只含有限初始投入（初始溶解物种和有限纯相），足量相不进入。没有反应联系两个物种时，它们在守恒空间中通常各自独立，由各自初始量确定。

### 相平衡

纯相活度为 1，不进入质量作用乘积。对相 $p$，令 $Q_p$ 为其溶解反应中水溶液物种的浓度乘积，定义

$$
\mathrm{SI}_p = \ln(Q_p/k_p).
$$

有限相的剩余量 $n_p$（每升溶液中的物质的量）必须满足互补条件

$$
n_p \ge 0,\qquad \mathrm{SI}_p \le 0,\qquad n_p\,\mathrm{SI}_p = 0.
$$

因此 $n_p > 0$ 时为 `present` 且近似饱和 $\mathrm{SI}_p = 0$；$n_p = 0$ 时为 `exhausted` 或 `absent`，可以欠饱和；$n_p = 0$ 且 $\mathrm{SI}_p = 0$ 是溶解/析出边界，按零剩余量报告。有限相的剩余量**不以初始加入量为上界**：另有可溶来源时析出量可以超过初始固体量，初始量为零的相也可以在过饱和时析出。有限相可以随加料耗尽或重新析出；模型不包含成核势垒或溶解速率。

初始量为 `"inf"` 的足量相没有剩余量，始终存在并始终满足 $\mathrm{SI}_p = 0$，不报告物质的量。它打开自身化学式方向，近似为大数值有限相是不允许的。水相只是足量相的一个普通例子，求解器不识别“溶剂”。

### 零浓度与约束充分性

所有水溶液物种都保留在未知量中：闭合状态包含全部水溶液物种，调节剂目标点只固定 $S$；没有来源的物种通过对数浓度下界趋近于零。所有有限相都参与候选相态搜索，守恒关系不要求非负整数基。

对每个候选的有限相状态，结构矩阵必须列满秩：闭合状态的未知量是全部水溶液浓度和当前有限相量；调节剂状态再加该侧剂量，剂量列是投影后的试剂向量。不满秩时以 `ValueError` 报告约束不足。不超过 10 个有限相时在构造时枚举全部状态，更多时逐个候选检查。结构上可行不保证数值上可行；没有同时满足等式、容差和全部相态条件的候选时抛出 `RuntimeError`。静默截断不会替代缺失的试剂。

## 数值方法与容差

所有非固定水溶液浓度和当前有限相剩余量都取自然对数求解，边界为 $[-700, 700]$；闭合状态的全部浓度都是对数未知量。调节剂目标点还以自然对数求解正剂量 $t = \exp(\log t) > 0$，与浓度和相量共用边界；负剂量试探仅用于确认边界。默认初值不严格位于边界内时抛出 `ValueError`。

默认初值来自有限初始投入和各守恒方向的物料尺度。非零化学式方向没有有限物料尺度且没有正初始量时，物种或活性相对数初值取 $-400$；没有物料化学式且无正初始量的方向取 $-20$。调节剂目标点优先以闭合状态为参考，为试剂直接投入的物种和可能的活性相提供与估计剂量相符的初值，并尝试不同的剂量初值与缩放的初值。

等式残差包括无量纲的对数质量作用与饱和方程，以及按物料尺度归一化的投影物料衡算；没有有限物料尺度的方向用当前绝对物料项加固定下限 $10^{-150}$ 归一化。有物质的方向，其尺度包含有限初始投入和当前剂量的绝对试剂投入。所有等式残差有限且绝对值最大不超过 $10^{-8}$ 才接受；相态还须满足：

- 不存在的有限相 $\mathrm{SI}_p \le 10^{-8}$；
- 存在相的剩余量若不大于体系物料尺度（最大有限库存、水溶液物料和相量）的 $10^{-10}$，按耗尽/不存在处理并重新检查无固相状态。

因此 `exhausted` 相可能略欠饱和或恰在容差内饱和；`present` 相必有正剩余量并近似满足 $\mathrm{SI}_p = 0$。

候选相态搜索会切换空相态、上一点相态及全相态，活性相不足时转为耗尽，缺失相过饱和时析出。沿每侧从 $x_0$ 向外求解时复用上一点解作为初值，失败时用默认初值重试；`solve_initial()` 只求单一闭合状态，不做扫描热启动。

确认可达性边界时，不用任意局部不收敛作为证据：先检查非负剂量的线性物料可行性松弛（唯一确定的未知浓度被精确代入），不可行即证明不存在非负剂量的物理平衡；若正剂量失败但存在满足全部方程和相态规则的负剂量解，则证明继续需要负剂量。只有这类证据成立才静默截断。

平衡常数、初始量和浓度必须使用一致的单位。模型采用理想稀溶液质量作用，不包含活度系数、非理想混合、非化学计量固体或气体逸度。

## 结果、命令行与 Python API

命令行按 `display_species`（省略时为全部水溶液物种）绘制浓度–自变量曲线，横轴名称取自 `independent_variable.label`，纯相不画入浓度图。结果总含闭合点；`mark_initial` 为 `true` 时额外用竖直虚线标出闭合坐标，单点结果与标记重合时不重复画线。文件不存在、JSON5 语法错误、字段或约束校验失败、求解失败时，命令以状态码 `2` 退出并在标准错误给出无回溯的信息；确认的可达性截断不报错。

```python
from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver
from pHES.visualizer import plot_speciation

equilibrium = EquilibriumInput("examples/H2A.json5")
solver = EquilibriumSolver(equilibrium)

states = solver.solve()              # {坐标值: EquilibriumState}，按键升序，总含闭合点
state = solver.solve_at(7.0)         # 单点；缺侧、不可达或需负剂量时抛 ValueError
initial_state = solver.solve_initial()  # 闭合零投料状态，坐标可在网格之外

assert state.value == 7.0
assert state.variable == "pH"
assert state.adjuster in (None, "HCl", "NaOH")
assert state.dose >= 0.0
assert initial_state.adjuster is None
assert initial_state.dose == 0.0
assert initial_state.value in states

water = state.phases["water"]
assert water.status == "excess"
assert water.amount is None
assert abs(water.saturation_index) <= 1e-8

figure, axes = plot_speciation(
    states,
    species=equilibrium.display_species,
    initial_state=initial_state,
)
figure.savefig("speciation.png")
```

`EquilibriumInput` 接受 `str` 或任意 `os.PathLike[str]`。`EquilibriumState` 的字段：

- `value`：当前坐标值；`variable`：坐标名称（`solve_initial()` 的 `value` 由闭合解计算）。
- `concentrations`：全部已声明水溶液物种的浓度，含 `H⁺`、`OH⁻` 和调节剂反离子。
- `phases`：每个已声明纯相对应一个 `PhaseState`。
- `adjuster`：所用试剂名称，闭合点为 `None`；`dose`：每升试剂投入量，闭合点为 `0.0`。别名 `adjuster_name`、`reagent`、`reagent_name` 返回同一名称，`adjuster_amount`、`reagent_amount` 返回同一剂量。

`PhaseState.status`：

| 状态 | `amount` | 含义 |
| --- | --- | --- |
| `present` | 正数，每升该纯相的物质的量 | 有限相有正剩余量并近似饱和。 |
| `exhausted` | `0.0` | 初始有限量大于零，平衡后无剩余；可能欠饱和或在边界。 |
| `absent` | `0.0` | 初始有限量为零且未析出。 |
| `excess` | `None` | 初始量为 `"inf"`，始终存在。 |

`saturation_index` 是自然对数 $\ln(Q/k)$，对返回状态总是数值。

`EquilibriumSolver.solve_initial()` 返回不额外加料的单一闭合状态，不固定任何物种，也不使用网格热启动。`solve()` 返回含闭合点与两侧可达网格点的字典，按键升序；它静默截断未配置侧和确认的可达性边界，但不吞掉结构或数值错误。

`plot_speciation` 接受结构化状态或 `{坐标值: {物种名: 浓度}}` 映射。结构化状态用 `state.variable` 作横轴名，普通映射默认 `Independent variable`，也可用 `xlabel` 指定。关键字参数 `species` 指定显示的物种及顺序；名称不在第一个结果中时抛 `KeyError`。`initial_state` 接受闭合 `EquilibriumState`，在其 `value` 处画竖直虚线且不加入图例、不修改结果；若标记不在结果坐标范围内、结果为空，或标记的自变量名与结构化结果不一致，抛 `ValueError`。函数返回根 `Figure`：传入 `SubFigure` 中的 `Axes` 时返回所属根图。

### 输入电荷一致性

`EquilibriumInput` 在解析末尾自动检查电荷；所有通过解析器加载的输入都会执行：

- 每个均相反应和纯相溶解反应电荷守恒；纯相按中性处理，因此带电足量相不能作为离子储库。
- 每单位 `adjusters[side].additions` 的总电荷为零；不会自动补充反离子。
- 有限初始投入的总电荷为零，允许的浮点舍入误差不超过总绝对电荷的 $10^{-12}$；初始投入中的反离子必须显式声明。

这些规则限制输入本身；电中性由保留的守恒关系随物料衡算满足，不需要也不应再添加重复方程。`validate_charge_balance` 是解析器调用的电荷检查函数，传入可选的 `adjusters` 时也检查单位剂量；`validate_charge_balance_constraints` 先调用 `validate_constraints`（只投影足量相）再做同样的电荷检查并返回 `EquilibriumConstraints`，闭合与调节剂求解都使用这组约束。它们只校验和推导约束，不求解平衡：

```python
from pHES.constraints import validate_charge_balance_constraints

constraints = validate_charge_balance_constraints(
    equilibrium.species,
    equilibrium.reactions,
    equilibrium.phases,
    equilibrium.initial_amounts,
)
```

## 项目结构

```text
pHES/
  models.py             物种、反应、纯相、调节剂记录与严格基础校验
  parser.py             JSON5 读取、字段解析、调节剂解析与初始投入校验
  grid.py               自变量定义、网格验证与点数计算
  constraints.py        守恒关系推断、足量相方向投影、有限库存与电荷校验
  solver.py             结构秩检查、闭合初始平衡、显式剂量求解与结果记录
  visualizer.py         浓度绘图与初始坐标标记
  __main__.py           命令行入口
examples/H2A.json5      显式水相、HCl/NaOH 调节剂与 mark_initial 的二元酸示例
examples/CaCO3.json5    有限碳酸钙的 pH 依赖溶解与显式调节剂示例
examples/H2A_pOH.json5  以 pOH 为自变量的二元酸示例
examples/AgCl_NH3.json5 含多相与 NH₃ 配位的 pH 扫描示例
examples/output_hashes.json 各示例 solve() 数据的 SHA-256 摘要（单文件，不含完整结果或图像）
tests/                  标准库 unittest 回归测试、示例输出摘要工具与公共夹具
```

## 测试与代码检查

在仓库根目录运行：

```powershell
poetry run python -m unittest discover -s tests -v
poetry run ruff check .
poetry run pyright

# 仅在有意改动示例输入或求解结果后重新生成并审阅摘要
poetry run python -m tests.example_outputs
```

测试覆盖输入字段与严格类型校验、自变量物种与标签、显示物种子集、`mark_initial` 的严格布尔解析与初始标记绘图、调节剂字段校验与单位剂量电中性、从反应推断守恒关系、只开放足量相方向、闭合原点总在结果中且可位于网格之外、两侧互斥、单侧缺失与确认边界的静默截断、不可达单点异常、有限相溶解/饱和/边界与调节剂驱动的相切换、试剂反离子参与反应和沉淀、零初始量析出、数值零浓度极限、大小库存的尺度、多相共享化学计量、显式水电离、结构约束、不可行状态、CLI 错误输出，以及电荷校验的接受与拒绝。

示例回归测试直接读取 `examples/` 下的 JSON5 输入，计算每个示例 `solve()` 结果规范数据表示的 SHA-256，并与 `examples/output_hashes.json` 中以示例文件名为键的摘要比较。摘要文件是 UTF-8、两空格缩进的 JSON；只保存摘要，不保存完整输出或图像。参与哈希的数据是按原始坐标排序的状态数组，包含坐标、自变量名、调节剂、剂量、全部水溶液浓度和全部纯相状态；对象键排序后序列化为紧凑 UTF-8 JSON（无缩进、无末尾换行）。只在生成摘要时限制精度，不改变求解器返回值：网格坐标原样保留，闭合点坐标保留小数点后 6 位；剂量、相量及浓度保留 5 位有效数字，绝对值小于 `1e-150` 的浓度记为 `0.0`；饱和指数保留小数点后 5 位，舍入所得负零记为 `0.0`。名称、相态、`None`、精确零剂量及零相量保持不变。

这是减少浮点末位误报的哈希规范，不是数值容差比较，舍入边界仍可能使摘要改变。示例输入或求解结果有意变化时，运行 `poetry run python -m tests.example_outputs` 重新生成摘要文件，并在提交前审阅改动。其余单元测试在测试代码内构造所需模型；`tests/fixtures.py` 提供解析、模型构造、相量与电荷断言等公共夹具。

提交前必须在仓库根目录运行 ruff 和 pyright 并确保全部通过，同时确认相关测试通过。

## 参与开发

提交更改前请阅读 `AGENTS.md`。文档同步是完成变更的必要部分：凡涉及功能行为、输入格式、数值约束、命令行或 Python API、依赖、项目结构或开发流程的修改，都必须在同一次变更中更新受影响的 `README.md`（中文用户文档）和 `AGENTS.md`（英文贡献者指南）。

## 许可证

本项目采用 MIT 许可证，详见 `License`。
