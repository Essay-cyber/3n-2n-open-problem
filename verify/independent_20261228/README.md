# 复算指南 · Arithmetic checks for 27–28 December 2026

[22 篇研究稿与配套脚本 · Manuscript and script index](../../overview/RESEARCH_20261227_28.md) · [12 月 26 日复算 · Previous checks](../independent_20261226/README.md)

## 一键复算 · Run all checks

在仓库根目录运行。请将 Python 3.12 和 Node.js 加入 PATH，无需安装第三方包。  
Run from the repository root with Python 3.12 and Node.js on PATH. No third-party packages are required.

```sh
python verify/independent_20261228/run_checks.py
```

[运行器](run_checks.py)依次执行 18 个 Python 脚本和 [JavaScript 附录 A、B](Waring_SAC_Square_Bits_Check.cjs)，遇到第一个非零退出码时停止。两段 JavaScript 来自[平方记录稿](../../papers/independent/Waring_SAC_Square_Bits_20261228.md)，单列文件将返回值打印到终端。

The [runner](run_checks.py) stops on the first nonzero exit code. It runs 18 Python scripts and a Node.js file with both square-record appendices. The standalone file prints the two return values. The older root workflow runs separately.

## 单独运行 · Individual examples

```sh
python -I -B -X utf8 verify/independent_20261228/Waring_Jacobi_Translation_Check.py
python -I -B -X utf8 verify/independent_20261228/Waring_SAC_Block_Quotients_Check.py
node verify/independent_20261228/Waring_SAC_Square_Bits_Check.cjs
```

## 本次复算 · Recorded run

2026-12-29 · Python 3.12.10 · Node.js 26.13.0  
全部脚本执行成功。All scripts exited successfully.

| 核验 · Check | 样例与计数 · Selected counts |
|---|---|
| [Jacobi 平移](Waring_Jacobi_Translation_Check.py) | 299 组端点 · 40,960 Jacobi comparisons · 5,644,413 shifted centre positions for 56 ≤ n ≤ 106 |
| [分块商](Waring_SAC_Block_Quotients_Check.py) | 6,231 nonzero finite-field maps · 240 blocks · 5,372,268 ordered pairs |
| [全局次数](Waring_SAC_Global_Degree_Check.py) | 1,673,954 window integers for 4 ≤ n ≤ 12 · 65,515 nonidentity inertia labels |
| [平方记录](Waring_SAC_Square_Bits_Check.cjs) | 20,333 records · 101,665 readings · 75,482 gap refinements |
| [多重幂读位](Waring_Joint_Power_Bits_Check.py) | 30 large-index sample decodings |

程序核对选定的恒等式、常数、有限样例和人工模型。它们没有重扫全部历史区间，没有独立验证 SAC 基础定理或外部特征和定理，也没有证明 Jacobi 稿的式（23）。

These tests cover selected identities, constants, finite examples and synthetic models. They do not rerun the historical interval certificate, formalize the proofs, verify foundational SAC or character-sum inputs, or establish inequality (23) of the Jacobi note. See the [index](../../overview/RESEARCH_20261227_28.md) for dependencies and scope.
