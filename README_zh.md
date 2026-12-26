# 华林取整问题的算术张量几何研究（F1–F129）

> **2026 年 12 月 26 日** · 新增[单个候选的移位乘积与大素因子](papers/independent/Waring_Shift_Squares_20261226.md)和[20 段上界](papers/independent/Waring_20_Blocks_20261226.md)等研究稿。全范围段数上界依赖既有有限证书，仍允许孤立反例。原猜想尚未解决。[独立研究索引](overview/F105_F129_INDEX.md#independent-notes) · [复算说明](verify/independent_20261226/README.md)

> **2026-12-24 更新：** [F105–F129 研究稿件与复算资料总索引](overview/F105_F129_INDEX.md)（含恢复的 F121/v37）。下方 F1–F104 总览和 CI 为历史首发版本；后续成果以各稿条件、依赖及复算说明为准。原猜想仍未解决。

[![Verification](https://github.com/Essay-cyber/3n-2n-open-problem/actions/workflows/verify.yml/badge.svg)](https://github.com/Essay-cyber/3n-2n-open-problem/actions/workflows/verify.yml)
[![Code License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Docs License: CC BY 4.0](https://img.shields.io/badge/Manuscripts-CC%20BY%204.0-lightgrey.svg)](LICENSE)

**[English](README.md)** | **简体中文** | **[全景研究总览（F1–F104）](overview/RESEARCH_OVERVIEW.md)**

---

> ### 研究状态与诚实边界声明
>
> **原华林取整猜想尚未证明。**
>
> 对一切整数 $n \ge 2$，原猜想要求证明
> $$\left\lfloor \frac{3^n - 1}{2^n - 1} \right\rfloor = \left\lfloor (3/2)^n \right\rfloor,$$
> 它等价于目标区间 $[x_n, x_n + L_n]$（其中 $x_n = (3/2)^n,\ L_n = (3/4)^n$）内不包含整数。
>
> - 本仓库**不宣称证明了原猜想**，也**未提高** $\|(3/2)^n\|$ 的无条件有效距离底数（仍未突破经典一维超几何极限 $\approx 0.58077$）。
> - 本仓库公开发布 F1–F104 全部阶段性研究成果，均为**严格的无条件结构定理、障碍/不可能性定理、反例必要条件与可独立离线复算的精确整数证书**。
> - 原 F1–F104 版核心复算程序**零第三方依赖**（仅使用 Python 3.10+ 标准库与 Node.js `BigInt`），全程采用**精确整数、有理数及向外舍入的区间算术**，不依赖浮点数近似。

---

## 核心成果总览（五大专题，F1–F104）

全部 104 项阶段成果按数学逻辑归并为五条主线（完整技术综述见 [`overview/RESEARCH_OVERVIEW.md`](overview/RESEARCH_OVERVIEW.md)）：

| 专题模块 | 覆盖编号 | 代表性核心定理与数据 | 适用边界与剩余障碍 |
| :--- | :--- | :--- | :--- |
| **一、一维超几何核与局部同余格奠基** | F1–F53 | 建立基础积分三元组 $P=(1-w)^m Q + w^A E$ 的精确求值格指数公式（F50）、两段素数幂刻画与单变量有效距离分析。 | 单变量核撞上经典 $\approx 0.58077$ 壁垒。 |
| **二、算术张量格与高重根障碍** | F54–F66, F75, F82 | 合并参数后在 $[x_n, x_n+(3/4)^n]$ 上统一构造指数级小二次式（$n \ge 1.2\times 10^{10},\ s\ge 0.1964M$，范数 $< e^{-0.000075M}$）；$k=256$ 高阶张量将独立小多项式数量推进至 **169 条**（$< e^{-29M}$）与 **191 条**（$< e^{-0.011M}$）；证明反例必诱发 **76 重**（单条）与 **37 重**（129+ 条）共同整数根；证明单重素因子处完整合并张量格与原乘积格局部完全重合（F82）；给出 $2$-同源 Frey 曲线判别式与实周期判据（F66）。 | 假想整数根处的非消失性尚未解决；单靠体积与消失阶无法导出矛盾。 |
| **三、两段同余连分数判据与小分母排除** | F67–F74, F76 | 对 $\xi = ((3/2)^n - b)/P$ 建立连分数双向判据与跳跃条件 $q \mid P,\ q'/q > e^{0.00167M}$；无条件严格排除小分母端，证得反例须满足 $q > e^{0.43164M} > P^{0.501} > \sqrt{P}$（$v_2(Y)/n \ge 0.1932$ 时提高至 $e^{0.64572M}$）；保留素因子分布后候选约数占比 $|\mathcal{D}|/\tau(P) < 10^{-465000}$（纯约数计数，非概率）。 | 当 $q = P$ 时额外整除因子退化为 $1$；原格第 151 层换向是反例的必要结果。 |
| **四、参数微分理论、模 $p^2$ 检验与二进制进位** | F77–F81 | 证明完整格不存在统一的额外模 $p^2$ 线性约束（F77）；用 Möbius 变换证明保幂导数永远落回旧格（F78）；给出普通微分对张量格局部指数的精确降阶公式 $v_p(I^{(\ell)}) = (r-\ell)_+((r-\ell)_++1)/2$（F79）；在 $n=39, 63$ 打破共同根障碍补出第三条独立小二次式（F80）；建立 NAF 零段与逆向进位约束并完成至 $10^5$ 统计检验（F81）。 | 普通微分在假想整数根（$q=1$）处仍受整值性壁垒 $|H(Y)| \ge 1$ 限制。 |
| **五、双变量有理核、多极点正定构造与平方和约分** | F83–F104 | 用 367 个参数矩形严格排除 $(u-v)^{2h}$ Selberg 核在 $[x, x+0.581^n]$ 的可行性（F83–F84）；完整分类 $1/(C-uv)$ 单极点消元（F85）；发现六/五/四极点（$135, 153, 189, 2601$）及有理三极点精确对数消元，证得**全实轴严格正定性**（解决该族非零性），额外约分门槛连续降至 $9.991n \to 8.043n \to 6.739n \to 6.643n$ 位（最优 $\beta_* \approx 0.381776$）；证明 $3, 7, 11, 17$-进无限序列精确分母公式及 $n > 1.2\times 10^{10}$ 多素数同时赋值；建立相邻积分平方和约分界、结式候选唯一性与 24 组有限排除证书（F102–F104）。 | 彻底排除实根后，高度账单仍为正（四极点 $6.643n$ 位；平方和在 $(0.838, 0.338)$ 未约分门槛为 $0.3108n$ 位）。 |

---

## 快速复现指南

### 运行环境

- **Python 3.10+**（仅依赖标准库，无需安装任何第三方包）
- **Node.js 18+**（可选，仅运行 `verify/f77_f81/verify_f80_certs.js` 与 `verify/f82_f86/selberg84.cjs` 时需要）

### 一键运行复算套件

```bash
# 查看全部可验证阶段
python run_all_checks.py --list

# 运行快速离线复核（推荐，也是 GitHub Actions 默认检查档）
python run_all_checks.py --fast

# 运行完整复算套件（包含耗时更长的全矩形与全遍历核验）
python run_all_checks.py --all

# 单独运行某一阶段（例如 f72_f76、f93_f98、f99_f104）
python run_all_checks.py --stage f72_f76
```

> 默认只执行只读核验，**不会覆盖**已有证书文件（如需重新搜索生成 `products54.py` 或 `gram.py` 的证书，需显式传入 `--regenerate`）。

---

## 分阶段复核清单

| 目录 | 核心核验命令 | 运行环境 | 核验内容与证书规模 |
| :--- | :--- | :--- | :--- |
| `verify/f11_f53` | `python check_f11.py`、`check_atg_*.py` | Python 3.10+ | F11–F53 早期谱分析、区间估计与素数指数检验 |
| `verify/f54_f57` | `python verify54.py`、`bounds54.py` | Python 3.10+ | 9 条不可约小二次式 JSON 证书与大指标体积界 |
| `verify/f58_f62` | `python bounds58.py`、`gap59.py`、`roots62.py`、`audit58.py` | Python 3.10+ | $k\le 256$ 独立条数、$n=39,63$ 间隙、76/37 重消失阶 |
| `verify/f63_f66` | `python bounds63.py`、`audit63.py`、`span65.py` | Python 3.10+ | 154/170 条独立小式、264,825 行张成秩与 4,054 组整模型 |
| `verify/f67_f71` | `python -I -S -B offline.py` | Python 3.10+ | 256 层面积证书、414 万次素数幂判定、连分数与中心化判据 |
| `verify/f72_f76` | `python -I -S -B offline.py` | Python 3.10+ | 9 组距离界、$q>P^{0.501}$、约数占比 $<10^{-465000}$、191 条独立式 |
| `verify/f77_f81` | `node verify_f80_certs.js` | Node.js | $n=39,63$ 普通微分第三条小二次式的精确 BigInt 提升与范数 |
| `verify/f82_f86` | `python -I -S -B offline.py` 与 `node selberg84.cjs` | Python 3.10+ & Node.js | F82 完整格对比、367 矩形 Selberg 排除、六极点精确高度 |
| `verify/f87_f92` | `python verify.py`、`rates.py`、`height.py`、`rays.py` | Python 3.10+ | 225 项 Bernstein 正定证书、五极点高度、$7,11$-进无限序列 |
| `verify/f93_f98` | `python check4.py`、`four.py`、`audit.py`、`joint.py`、`budget.py` | Python 3.10+ | 四极点正定与高度、$n>1.2\times 10^{10}$ 处 $7,11,13$ 与 $3,17$ 同时赋值 |
| `verify/f99_f104` | `python audit.py`、`lift.py`、`bounds.py`、`smooth.py`、`compare.py`、`cross.py` | Python 3.10+ | 最优 $\beta_*$、三条 $17$-进无限序列、24 组平方和排除证书 |

---

## 本地一键整理目录说明

如果你本地仍分散保存着各阶段的 `.zip` 压缩包与单篇 `.md`/`.pdf` 稿件，可直接运行随附的 `organize_repo.py` 自动完成去重、英文重命名、脚本归档与 GitHub ID 替换：

```bash
python organize_repo.py \
  --src /path/to/your/raw_files \
  --dst /path/to/clean_github_repo \
  --github-id Essay-cyber \
  --repo-name 3n-2n-open-problem
```

---

## 引用与开源协议

- **引用格式**：见 [`CITATION.cff`](CITATION.cff)（推送至 GitHub 后自动在侧边栏生成 BibTeX 引用卡片）。
- **开源协议**：所有脚本与代码采用 **MIT License**；所有研究手稿、PDF 与文档采用 **CC BY 4.0**。详见 [`LICENSE`](LICENSE)。
