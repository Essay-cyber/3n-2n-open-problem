# 复算指南 · Arithmetic checks for 29–31 December 2026

[稿件与脚本对照表 · Reading guide](../../overview/RESEARCH_20261229_31.md) · [上期复算 · Previous checks](../independent_20261228/README.md)

## 先跑最新两篇 · Start with the two latest drafts

在仓库根目录运行，只用 Python 3.12 标准库。下列命令检查[23 个商系数](Waring_Full_Quotient_Check.py)和[混合指数缩放](Waring_Mixed_Scaling_Check.py)两稿中的常数、区间及代数恒等式。

From the repository root, run the following command with Python 3.12. Both scripts use only the standard library. They check numerical margins, interval covers and algebraic identities.

```sh
python verify/independent_20261231/run_checks.py --group core
```

## 按依赖分组 · Choose checks by dependency

| 选项 / Flag | 程序数 / Count | 依赖与覆盖 / Requirements and scope |
|---|---:|---|
| `--group core` | 2 | Latest two drafts, included in `stdlib` · 最新两篇，已包含在标准库组中 |
| `--group stdlib` | 36 | Python 3.12 standard library · Python 标准库 |
| `--group symbolic` | 3 | Python 3.12, SymPy and mpmath · 二次提升、参照重建、逐层解码 |
| `--group node` | 2 | Node.js 20+ · 强制奇异性与三个移位的 JavaScript 附录 |
| `--group all` | 41 | Default, all Python and JavaScript checks · 默认执行所有 Python 和 JavaScript 检查 |

建议在虚拟环境中安装两项 Python 依赖，并确保 Node.js 已加入 PATH。运行器按固定列表执行脚本，任一失败即退出。部分跨指标合成样例运行时间较长。请勿关闭断言。

Use a virtual environment for the two Python dependencies and make Node.js available on PATH. The [runner](run_checks.py) stops on the first error. Some synthetic examples spanning many indices can take several minutes. Leave assertions enabled.

```sh
python -m pip install sympy mpmath
python verify/independent_20261231/run_checks.py
```

## 单独运行 C++ 对照样例 · Optional C++ example

[跨指标重根稿](../../papers/independent/Waring_Anchor_Root_20261231.md)第 6 节另有一个 [C++17 程序](Waring_Anchor_Root_Large.cpp)。它使用 GMP 和 GMP 的 C++ 接口，构造一个大指标的合成对照。上述 41 项不含这一步。

Section 6 of the anchor-root draft includes a separate synthetic example at a large index. Compile it with a C++17 compiler and the GMP development headers and libraries. On Ubuntu the development package is `libgmp-dev`.

```sh
g++ -std=c++17 -O2 verify/independent_20261231/Waring_Anchor_Root_Large.cpp -lgmpxx -lgmp -o anchor_large
./anchor_large
```

## 结果的含义 · Interpretation

脚本核对稿件指定的有限计算。合成对照中的分子可能与真实纯幂不同。测试通过不能排除孤立反例，也不能替代独立的数学审阅。

The checks address finite calculations in each draft. Synthetic examples can use a numerator different from the actual pure power. Passing the checks leaves the possibility of an isolated failure open. The proofs require independent review.
