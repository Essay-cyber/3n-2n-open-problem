# 2026-12-26 独立研究复算说明 / Arithmetic checks

[研究索引 / Research index](../../overview/F105_F129_INDEX.md#independent-notes) · [已有区间证书 / Finite certificate](../independent_block_20261223/README.md)

这些脚本检查整数和有理数计算、参数不等式与部分构造样例。它们没有形式化验证几何证明，也没有重新计算整个有限区间。原猜想仍未解决。

The scripts check arithmetic, bounds and examples. The full-range block counts rely on the archived finite certificate. The root verification workflow covers the earlier release. Run these checks separately.

## 从仓库根目录运行 / Run from the repository root

使用 Python 3.12，保持断言开启。前八个脚本只用标准库。最后的格与数字脚本另需 SymPy。两处日志参数均指向仓库已有的分块记录。

Use Python 3.12 with assertions enabled. Only the lattice and digits script requires SymPy. The two CSV arguments below enable checks against the archived log.

```sh
python verify/independent_20261226/Waring_Shift_Squares_Check.py
python verify/independent_20261226/Waring_20_Blocks_Check.py
python verify/independent_20261226/Waring_Carry_Rank_Check.py
python verify/independent_20261226/Waring_Depth_Check.py
python verify/independent_20261226/Waring_2adic_Check.py
python verify/independent_20261226/Waring_Quadratic_Check.py
python verify/independent_20261226/Waring_26_Check.py verify/independent_block_20261223/block_log.csv
python verify/independent_20261226/Waring_75_Check.py verify/independent_block_20261223/block_log.csv
```

在带有 SymPy 的环境中运行最后一项。 / Run the last check in an environment with SymPy installed.

```sh
python verify/independent_20261226/Waring_Lattice_Digits_Check.py
```

## 各稿与检查范围 / Coverage

| 研究稿 | 脚本 | 本次复算范围 |
|---|---|---|
| [单个候选的移位乘积与大素因子](../../papers/independent/Waring_Shift_Squares_20261226.md) | [Shift_Squares](Waring_Shift_Squares_Check.py) | 平方根截断、计数常数、共同评价与对照样例。没有验证外部素数计数定理。 |
| [20 段上界与有符号整数评价的精确区间](../../papers/independent/Waring_20_Blocks_20261226.md) | [20_Blocks](Waring_20_Blocks_Check.py) | 核对 11 组参数和 61 段覆盖，重算前缀与 24 个小切片，其余 37 个沿用既有记录。 |
| [跨指标整数评价、进位矩阵的秩与长零段](../../papers/independent/Waring_Carry_Rank_20261226.md) | [Carry_Rank](Waring_Carry_Rank_Check.py) | 进位矩阵、短窗口代价和人工轨道。 |
| [两个候选能共存的 3 进深度与带乘数的例外段](../../papers/independent/Waring_Depth_20261226.md) | [Depth](Waring_Depth_Check.py) | 参数不等式、投影及计数恒等式。 |
| [完整 2 进整除、带权移位的平方类与 F121 的两个素数窗口](../../papers/independent/Waring_2adic_Window_20261226.md) | [2adic](Waring_2adic_Check.py) | 同余和平方类的人工样本。 |
| [平方类分离与二次对应](../../papers/independent/Waring_Quadratic_20261226.md) | [Quadratic](Waring_Quadratic_Check.py) | 二次对应常数和人工平方样本。 |
| [26 段上界与有理变换的限制](../../papers/independent/Waring_26_Blocks_20261226.md) | [26](Waring_26_Check.py) | 26 段及长段参数，传入日志后复算 12 个小切片。 |
| [失败段计数与扰动轨道的回溯深度](../../papers/independent/Waring_75_Blocks_20261226.md) | [75](Waring_75_Check.py) | 75 段参数与日志覆盖。 |
| [多移位共同评价的升维限制与有理基数轨道的逐点分离](../../papers/independent/Waring_Lattice_and_Digits_20261226.md) | [Lattice_Digits](Waring_Lattice_Digits_Check.py) | 结果式、齐次形式和有理轨道样本。 |
| [多移位大阶素因子的共同非零整数评价](../../papers/independent/Waring_Common_Evaluation_20261226.md) | 无单独脚本 | 正文给出格与整数评价的推导。 |

**本次发布的核验记录**　前八个脚本使用 Python 3.12.10 直接运行通过。发布环境缺少 SymPy，格与数字脚本在临时副本中用 Bareiss 整数消元和按子式展开分别计算行列式。两者结果一致，临时副本的其余检查通过。此处保留原版 SymPy 脚本。核验结果不代表独立审稿。

**Publication checks**　Eight scripts ran directly with Python 3.12.10. For the lattice script, SymPy was unavailable locally. A temporary copy compared fraction-free elimination with cofactor expansion for each determinant and passed the remaining checks. The archived script retains its original SymPy call.
