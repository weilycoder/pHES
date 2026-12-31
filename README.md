# pHES：pH 依赖的水溶液物种形态平衡求解器

pHES 是一个 Python 包，根据酸碱反应的平衡常数和各组分的总浓度，计算水溶液在不同 pH 下的物种平衡浓度，并用 Matplotlib 绘制物种形态分布图。

## 功能

- 读取 JSON5 格式的物种、反应、总浓度、`Kw` 和 pH 网格。
- 将 pH 网格上的每个点作为固定条件，联立质量作用定律与质量守恒方程求解物种浓度。
- 校验输入类型、数值范围、反应物种引用、质量守恒覆盖关系及零总浓度约束。
- 提供命令行绘图入口和可直接调用的 Python API。

## 环境要求与安装

需要 **Python 3.15 或更高版本**，并使用 [Poetry](https://python-poetry.org/) 管理环境。运行时依赖包括 NumPy、SciPy、Matplotlib 和 pyjson5。

在仓库根目录执行：

```powershell
poetry install
```

## 快速开始

运行自带的二元酸示例：

```powershell
poetry run python -m pHES examples/H2A.json5
```

命令求解输入文件中的全部 pH 点，并调用 Matplotlib 显示浓度–pH 曲线（纵轴为对数刻度）。当前命令行只显示图形，不负责保存图片；如需保存，请使用下方的 Python API。

查看命令行帮助：

```powershell
poetry run python -m pHES --help
```

## 输入文件格式

输入采用 JSON5，支持注释和尾随逗号。根对象必须且只能包含 `species`、`reactions`、`totals`、`Kw` 和 `pH` 五项。下面是一个二元酸体系示例：

```json5
{
  "species": {
    "H+": { "charge": 1, "components": {} },
    "OH-": { "charge": -1, "components": {} },
    "H2A": { "charge": 0, "components": { "A": 1 } },
    "HA-": { "charge": -1, "components": { "A": 1 } },
    "A2-": { "charge": -2, "components": { "A": 1 } }
  },
  "reactions": {
    // H2A <-> H+ + HA-
    "Ka1": { "k": 4.5e-7, "nu": { "H2A": -1, "H+": 1, "HA-": 1 } },
    // HA- <-> H+ + A2-
    "Ka2": { "k": 4.7e-11, "nu": { "HA-": -1, "H+": 1, "A2-": 1 } }
  },
  "totals": { "A": 0.1 },
  "Kw": 1.0e-14,
  "pH": [0.0, 14.0, 0.1]
}
```

各字段含义如下：

| 字段 | 类型 | 说明 |
| --- | --- | --- |
| `species` | 对象 | 键为物种名称，值包含整数 `charge` 和对象 `components`。`components` 的键为组分名称，值为该物种中组分的整数个数。 |
| `reactions` | 对象 | 键为反应名称，值包含浮点数 `k` 和对象 `nu`。`nu` 的键为物种名称，值为整数化学计量数：生成物为正，反应物为负。 |
| `totals` | 对象 | 键为组分名称，值为该组分的总浓度，必须为有限且非负的浮点数。 |
| `Kw` | 浮点数 | 水的离子积常数，必须有限且为正。 |
| `pH` | 数组 | 恰好三个浮点数 `[最小值, 最大值, 步长]`，均须有限，最小值不大于最大值，步长为正。 |

输入类型检查是严格的：`charge`、组分个数和化学计量数必须是 JSON 整数，`k`、`totals` 的值、`Kw` 和 `pH` 的三项必须是 JSON 浮点数。JSON5 中的 `1` 会被读为整数，因此这些位置应写成 `1.0`。缺少必需字段、出现未知字段、引用未定义的物种或使用非有限数值都会报错。

### pH 网格

求解器从 `pH[0]` 开始，以 `pH[2]` 为步长取点，最多生成 10,000 个点。网格包含 `pH[1]`，前提是它恰好落在步长上；若不能整除，最后一个点小于最大值。超过 10,000 点的输入会在求解前被拒绝。

## 计算模型与约束

在每一个 pH 点，氢离子和氢氧根浓度由输入固定，不作为数值未知量求解：

```text
[H+] = 10^(-pH)
[OH-] = Kw / [H+]
```

`H+` 和 `OH-` 是内置的固定离子，可以在 `species` 中省略，但仍可在反应中引用；它们不会出现在求解结果里，也不需要各自对应一个显式反应。物种的 `components` 中则不能把 `H+` 或 `OH-` 作为组分。

对于每个反应，pHES 按 `nu` 建立质量作用方程：化学计量数为正的物种出现在乘积的分子中，为负的物种出现在分母中，平衡常数固定为 `k`。例如反应 `H2A <-> H+ + HA-` 对应：

```text
k = [H+] * [HA-] / [H2A]
```

对于 `totals` 中的每个组分，各非固定物种的浓度按其组分个数加权求和，结果等于给定的总浓度。一个体系必须满足以下结构条件：

- 每个参与求解的非固定物种至少在一个反应中具有非零化学计量数。
- 每个 `totals` 组分至少被一个非固定物种包含；`H+` 和 `OH-` 不计入质量守恒的物种覆盖。
- 物种中出现的每个组分都必须在 `totals` 中给出总浓度。
- 若某组分的总浓度为 `0.0`，包含该组分的非固定物种浓度被精确置为 `0.0`，并从数值未知量中移除；涉及这些零浓度物种（化学计量数非零）的反应会被拒绝，因为正平衡常数不能同时满足零浓度和正浓度产物。
- 零总浓度组分在物种中的个数不能为负。

> **关于电中性与 `charge`：** `charge` 会被读取并校验为整数，但当前版本不把它代入质量作用方程或质量守恒方程，也不要求模型中的物种满足电中性。原因是求解器把 pH 作为输入，而改变 pH 通常需要加入不参与其他反应的酸或碱；这些试剂会引入未在模型中显式表示、也未在图中绘制的离子，因此不能只用已建模的物种施加电荷平衡。未来提交可能会加入用于标定未加入调节 pH 试剂的体系的点；`charge` 可作为这类计算的输入，但当前版本尚未实现相关方程或标定功能。

## 数值方法与限制

求解器将非固定物种浓度的自然对数作为未知量，使用 SciPy 的 `least_squares`（`trf` 方法）同时最小化质量作用方程和归一化质量守恒方程的残差。浓度对数的边界为 `[-700, 700]`；每个物种的初始浓度由能够提供其组分的总浓度估算，若初始值的自然对数不严格位于 `(-700, 700)` 内，则抛出异常。

残差绝对值的最大值不超过 `1e-8` 时视为收敛，否则报告该 pH 点求解失败。沿 pH 网格求解时，当某一点失败，求解器会用默认初值重试一次；若仍失败则终止并报错。数值结果依赖输入的平衡常数与总浓度，请确保其量级和单位在物理上相互一致。

## 命令行行为

```powershell
poetry run python -m pHES examples/H2A.json5
```

- 成功时绘制各物种浓度随 pH 的变化曲线；图中不包含 `H+` 和 `OH-`。
- 文件不存在、JSON5 语法错误、字段校验失败、约束不满足或求解失败时，命令以状态码 `2` 退出，并在标准错误中给出不含 Python 回溯的错误信息。
- 也可以直接使用已安装环境中的 `python -m pHES` 代替 `poetry run python -m pHES`。

## Python API

```python
from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver
from pHES.visualizer import plot_speciation

equilibrium = EquilibriumInput("examples/H2A.json5")
solver = EquilibriumSolver(equilibrium)

# {pH: {物种名称: 浓度}}；不包含 H+ 和 OH-
results = solver.solve()

# 也可以只计算单个 pH：
one_point = solver.solve_at(7.0)

# 可传入自定义 Axes，也可用 log_scale=False 使用线性纵轴
figure, axes = plot_speciation(results)
figure.savefig("speciation.png")
```

`EquilibriumInput` 负责读取和校验文件；`EquilibriumSolver` 在构造时校验反应与质量守恒的结构约束；`ph_values()` 返回实际使用的 pH 列表。`plot_speciation` 接收上述嵌套字典并返回 `(Figure, Axes)`。

## 项目结构

```text
src/pHES/
  models.py       物种、反应记录及基础类型/数值校验
  parser.py       JSON5 读取、字段解析与交叉检查
  grid.py         pH 网格验证与点数计算
  constraints.py  反应覆盖、质量守恒覆盖和零总浓度约束
  solver.py       数值平衡计算
  visualizer.py   物种形态分布绘图
  __main__.py     命令行入口
examples/H2A.json5  二元酸示例输入
tests/              回归测试
```

## 测试

在仓库根目录运行：

```powershell
poetry run python -m unittest discover -s tests -v
```

测试覆盖输入结构约束、零总浓度处理、数值范围、极端总量/平衡常数、pH 点数上限以及命令行错误处理。

## 参与开发

提交更改前请阅读仓库中的 `AGENTS.md`。文档同步是完成变更的必要部分：凡涉及功能行为、输入格式、数值约束、命令行或 Python API、依赖、项目结构或开发流程的修改，都必须在同一次变更中更新受影响的 `README.md`（中文用户文档）和 `AGENTS.md`（英文贡献者与编码代理指南）；已知文档过时时不应视为任务完成。

## 许可证

本项目采用 MIT 许可证，详见 `License`。
