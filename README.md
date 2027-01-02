# pHES：恒温平衡浓度曲线求解器

pHES 是一个小型 Python 包，用于求解水溶液与纯相平衡并绘制浓度–`pX` 曲线。输入描述水溶液物种、反应、纯相、初始投入以及可选的显式调节剂；程序给出闭合零投料平衡，以及从该点沿已配置方向可达的网格状态。

**实现细节（模型方程、守恒关系、数值方法与容差、模块结构、测试与开发要求）见 [AGENTS.md](AGENTS.md)。本文件仅作使用说明。**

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

输入为 UTF-8 JSON5，支持注释与尾随逗号。根对象必须包含 `species`、`reactions`、`phases`、`initial_amounts` 和 `independent_variable`，可选 `adjusters`、`display`、`mark_initial`；其他字段会报错。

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
  "display": {
    "log": ["H₂A", "HA⁻", "A²⁻"],
    "linear": [],
  },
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
| `display` | 对象（可选） | 仅用于绘图的两类列表：`log` 使用对数纵轴，`linear` 使用线性纵轴；两类都可包含已声明水溶液物种与有限纯相。名称不得重复，两组中至少选择一个名称；省略时把所有水溶液物种放入 `log`。 |
| `mark_initial` | 布尔值（可选） | 是否额外绘制闭合坐标的竖直虚线；默认 `false`。必须为 JSON 布尔值。 |
| `independent_variable` | 对象 | 自变量；只含 `species`、`grid`，可选 `label`。 |

`species` 与 `phases` 共享命名空间，名称不能冲突。物种名、相名与 `initial_amounts` 的键必须完全匹配；每个纯相都必须在 `initial_amounts` 中出现，`0.0` 表示初始没有该相。

`reactions` 是按数组顺序编号的无名称列表，不接受旧的对象写法或元素内的 `name` 字段；反应相关的输入错误按一基序号定位，例如 `Reaction #1` 表示数组中的第一条反应。

所有标量按 JSON 实际类型严格检查：整数字段必须是 `int`，浮点字段必须是 `float`（例如 `0.1` 而非 `1`），布尔值不能当数字；`k`、初始量和 `grid` 必须有限。

`display` 只影响绘图，不改变求解和结果。它是可选对象，只能含 `log` 和 `linear` 两个数组，两组都按列出顺序选择已声明水溶液物种和有限纯相：物种取 `EquilibriumState.concentrations` 中的浓度，有限相取 `PhaseState.amount`（每升溶液中的平衡剩余量）。`log` 组画在左侧对数纵轴，`linear` 组画在右侧线性纵轴；只有 `linear` 组非空时，线性轴作为主轴。左侧对数纵轴固定标为 `Concentration or phase amount (mol L⁻¹) · log scale`；线性轴标题按其组内是否含有限相注明量，并追加 ` · linear scale`。两组都含曲线时，各自图例附在对应坐标轴上，紧邻曲线图及其横轴文字下方：左栏居中于绘图区左半部，右栏居中于右半部；两栏分别以加粗的 `Left axis — log` 与 `Right axis — linear` 为标题，字号为 8 磅。只有一组时，单一图例位于曲线图下方并使用相同字号，不添加左右分组标题。省略 `display` 时，所有已声明水溶液物种放入 `log`，`linear` 为空。

`log` 组的有限相继续使用截断：阈值取该组所选物种浓度和有限相剩余量中全部非零正值的最小值，`linear` 组的数据不参与阈值计算。低于阈值的对数相原始数值（包括 `exhausted` 与 `absent` 状态的 `0`）不绘制，恰好等于阈值的数值保留；被截断的原始点不会以阈值代替，曲线在该处断开。若截断点旁有高于阈值的可见点，则朝截断点移动两点横坐标间距的 $10^{-12}$，在该处画到阈值的短线。若某相的全部数据都被截断，图例仍保留相名，但图上没有可见的该相数据线。该截断只作用于 `log` 组有限相，不影响水溶液浓度。`linear` 组的所有曲线直接使用原始数值，包括有限相的 `0`。

两组中至少选择一个名称，名称不能重复（包括跨组重复），且每个名称都必须是已声明水溶液物种或有限纯相。初始量为 `"inf"` 的足量相不能列入任何一组。

`mark_initial` 只控制是否多画一条竖线，闭合平衡本身总会计算并作为结果点返回。

### 调节剂

`adjusters` 的每一侧必须恰好包含 `name` 和 `additions`：

- `name` 是非空字符串，仅用于结果与诊断；两侧名称不能重复。名称可以与其他物种或相相同。
- `additions` 是非空对象，键必须是已声明的**水溶液物种**（不能是纯相），值是严格正整数，表示每单位剂量投入的化学计量数。每单位剂量的总电荷必须为零，缺失的反离子不会自动补充。
- 方向只由目标坐标与闭合原点的大小关系决定，不从物种名或试剂名推断酸碱性。每侧至多一款试剂；任意非闭合状态只加入对应一侧的试剂。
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

例如只加有限 AgCl 固体写 `"AgCl(s)": 0.010`；同时加入可溶 NaCl 时再写 `"Cl-": 0.020`、`"Na+": 0.020`。电荷校验要求这些初始投入整体电中性，缺失的反离子会报错。

### 纯相与溶解反应

每个纯相只有一个溶解反应：该相自身的化学计量数必须恰好为 `-1`，其余参与者必须是水溶液物种，且至少有一个水溶液物种。纯相不能出现在均相反应或其他相的溶解反应中。

水的电离可写成一个初始量为 `"inf"` 的足量相，例如 $\mathrm{H_2O} \rightleftharpoons \mathrm{H^+} + \mathrm{OH^-}$，由该相的 `k` 给出水的离子积；没有 `Kw` 输入字段，也没有内置的 $[\mathrm{H^+}] = 10^{-\mathrm{pH}}$ 或隐含水相。

### 自变量与网格

`independent_variable.species` 可以是任意已声明的**水溶液物种**，坐标始终是 $-\log_{10}$ 该物种的浓度。`label` 省略时，`H⁺` 为 `pH`，`OH⁻` 为 `pOH`，其他物种为 `p` 加物种名；`label` 只影响坐标轴名称和错误信息。

`grid` 是 `[最小值, 最大值, 步长]`，三个值必须有限、最小值不大于最大值、步长为正，最多包含 10,000 个点，超限会在求解前报错。最大值为结果点当且仅当它落在步长上。

闭合坐标 $x_0$ 总是结果点，即使它不在网格内、位于网格两端之外或网格只覆盖一侧；与网格中的点重合时只返回一次。其余网格点按相对 $x_0$ 的位置分到两侧。

### 电荷一致性

除各字段自身的规则外，输入还必须满足：

- 每个均相反应和纯相溶解反应的净电荷为零；纯相按中性处理。
- 每单位 `adjusters[side].additions` 的总电荷为零。
- 有限初始投入的总电荷为零，只允许相对容差 $10^{-12}$ 以内的浮点舍入误差；反离子必须在 `initial_amounts` 中显式声明。

不满足这些规则的输入会在解析阶段报错。

## 结果、命令行与 Python API

命令行按 `display` 的两个分组绘图：`log` 组在左侧对数纵轴，`linear` 组在右侧线性纵轴，横轴名称取自 `independent_variable.label`。两组都可混合水溶液浓度和有限相的 $n/V$（单位 mol·L⁻¹）；省略 `display` 时，全部水溶液物种进入 `log`，不绘制纯相。左侧对数纵轴固定标为 `Concentration or phase amount (mol L⁻¹) · log scale`；线性轴标题按其组内是否含有限相注明量，并追加 ` · linear scale`。`log` 组有限相低于该组所选曲线全部非零正值最小值的原始点不绘制，恰好等于该阈值的点保留；在相邻可见点朝截断点移动局部横坐标间距的 $10^{-12}$ 处绘制短线表示截断。`linear` 组不截断，包括零值在内的原始数值都直接绘制。两组同时有曲线时，各自图例附在对应坐标轴上并紧邻曲线图及其横轴文字下方：左栏居中于绘图区左半部，右栏居中于右半部；两栏分别以加粗的 `Left axis — log` 与 `Right axis — linear` 为标题，字号为 8 磅。只有一组时，单一图例位于曲线图下方并使用相同字号，不添加左右分组标题。结果总含闭合点；`mark_initial` 为 `true` 时额外用竖直虚线标出闭合坐标，单点结果与标记重合时不重复画线。文件不存在、JSON5 语法错误、字段或约束校验失败、求解失败时，命令以状态码 `2` 退出并在标准错误给出无回溯的信息。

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
    display=equilibrium.display,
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
| `exhausted` | `0.0` | 初始有限量大于零，平衡后无剩余。 |
| `absent` | `0.0` | 初始有限量为零且未析出。 |
| `excess` | `None` | 初始量为 `"inf"`，始终存在。 |

`saturation_index` 是自然对数 $\ln(Q/k)$，对返回状态总是数值。有限相的剩余量不以初始加入量为上界：另有可溶来源时析出量可以超过初始固体量，初始量为零的相也可以在过饱和时析出；模型不包含成核势垒或溶解速率。

`EquilibriumSolver.solve_initial()` 返回不额外加料的单一闭合状态。`solve()` 返回含闭合点与两侧可达网格点的字典，按键升序；未配置的一侧和无法继续到达的网格点不会出现在结果中。`solve_at()` 不做这种省略：目标不可达、对应侧未配置或需要负剂量时抛出 `ValueError`，其他求解失败抛出 `RuntimeError`。

`plot_speciation` 接受结构化状态或 `{坐标值: {物种名: 浓度}}` 映射。结构化状态用 `state.variable` 作横轴名，普通映射默认 `Independent variable`，也可用 `xlabel` 指定。关键字参数 `display` 接受 `{"log": [...], "linear": [...]}`，两类分别使用左侧对数纵轴和右侧线性纵轴；结构化结果中，名称在 `concentrations` 中按浓度绘制，在 `phases` 中按每升溶液中的 `PhaseState.amount` 绘制。也兼容按顺序传入的普通序列：`log_scale=True`（默认）时整组进入 `log`，`log_scale=False` 时整组进入 `linear`；对象形式中的 `log`/`linear` 分组不受 `log_scale` 覆盖。对象形式的 `log` 组有限相阈值只取该组所选曲线非零正值的最小值，低于阈值的原始数值不绘制，恰好等于阈值的值保留；与截断区相邻且高于阈值的可见点朝截断点偏移局部横坐标间距的 $10^{-12}$ 后，会绘制到阈值的短线段。对象形式的 `linear` 组直接绘制原始数值，包括 `0`。旧式普通序列继续对其有限相使用截断，不受 `log_scale` 影响。

结果必须全部为结构化状态或全部为普通浓度映射，混合时抛 `TypeError`；普通映射无法提供纯相，因此纯相名称会按缺失名称以 `KeyError` 报错。其他名称缺失也抛 `KeyError`，足量相、空结果但显式传入 `display` 时抛 `ValueError`。省略 `display` 时按 `log_scale` 绘制全部水溶液物种且不选择纯相；传入空选择时不绘制曲线。左侧对数纵轴固定标为 `Concentration or phase amount (mol L⁻¹) · log scale`，不受该组是否含有限相影响；线性纵轴按其组内是否含有限相标为 `Concentration or phase amount (mol L⁻¹) · linear scale` 或 `Concentration · linear scale`。两组都含曲线时，各自图例附在对应坐标轴上并紧邻曲线图及其横轴文字下方：左栏居中于绘图区左半部，右栏居中于右半部；两栏分别以加粗的 `Left axis — log` 和 `Right axis — linear` 为标题，组内按 `display` 顺序排列，字号均为 8 磅；只有一组时使用单一图例，不按轴分节，也不添加左右标题。`initial_state` 接受闭合 `EquilibriumState`，在其 `value` 处画竖直虚线且不加入图例、不修改结果；若标记不在结果坐标范围内、结果为空，或标记的自变量名与结构化结果不一致，抛 `ValueError`。函数返回根 `Figure` 和主轴 `Axes`：传入 `SubFigure` 中的 `Axes` 时返回所属根图。

## 许可证

本项目采用 MIT 许可证，详见 `License`。
