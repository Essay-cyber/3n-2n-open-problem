# 华林取整问题

[![Verification](https://github.com/Essay-cyber/3n-2n-open-problem/actions/workflows/verify.yml/badge.svg)](https://github.com/Essay-cyber/3n-2n-open-problem/actions/workflows/verify.yml)
[![Code License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Docs License: CC BY 4.0](https://img.shields.io/badge/Manuscripts-CC%20BY%204.0-lightgrey.svg)](LICENSE)

**[English](README.md)** | **简体中文** | **[全景研究总览（F1–F104）](overview/RESEARCH_OVERVIEW.md)**

**原猜想仍未解决。** 对每个整数 $n\ge 2$，下式是否恒成立？

$$
\left\lfloor\frac{3^n-1}{2^n-1}\right\rfloor
=\left\lfloor(3/2)^n\right\rfloor
$$

令 $x_n=(3/2)^n$。等式失败当且仅当 $0<\lceil x_n\rceil-x_n<(3/4)^n$。本项目研究如何排除这样的单个指标。当前工作尚未提高全指标的无条件有效距离底数。

## 最新进展 · 2026 年 12 月 31 日

[按主题阅读 41 篇新稿](overview/RESEARCH_20261229_31.md) · [复算指南](verify/independent_20261231/README.md) · [最新稿全文](papers/independent/Waring_Full_Quotient_20261231.md)

**一个非零整数能通过多少层整除检验？** 12 月 29–31 日的研究从窗口计数推进到纯幂商系数。在最新稿的假设下，第 3 个商系数 $d_2$ 非零，却能同时被 $A^3$ 和 $B^4$ 整除，其中 $A$ 是 2 的幂，$B$ 是 3 的幂。这解释了为什么两端同时整除仍不足以迫使整数为零。

假设某个 $n\ge 20\,000\,000$ 使等式失败。记 $V_n=\lceil(3/2)^n\rceil$、$E_n=2^nV_n-3^n$、$m=\log_2(3^n/E_n)$。在[最新稿](papers/independent/Waring_Full_Quotient_20261231.md)式（1）至（5）的缩放和次数、高度条件下，23 个商系数之间的非平凡整系数多项式关系，其最小系数高度满足

$$
2^{m/24-24}<\mu_\infty\le 2^{m/24+1}.
$$

这里的高度按系数绝对值的最大值计算。上面的双端整除结论还要求 $3\nmid V_n$。指数 $1/24$ 描述这种关系的高度，原问题的全指标距离下界仍未提高。

| 阅读顺序 | 主要内容 | 限制 |
|---|---|---|
| [23 个商系数与双端整除](papers/independent/Waring_Full_Quotient_20261231.md) | 第 4 节给出高度的双边界，第 7 节提取次数至多 3 的三进同余。 | 还需利用同一条关系在实数和三进处的系数约束排除真实误差。 |
| [混合指数缩放](papers/independent/Waring_Mixed_Scaling_20261231.md) | 任意大小的反例误差都能转入首层检验。 | 变换后两个指数通常不同，不能当作新的同指数反例。 |
| [三维检验与商系数分离](papers/independent/Waring_Quotient_Alternative_20261231.md) | 在给定窗口内区分二次小值与 19 个商系数分离两种情况。 | 合成候选的稀疏性不能排除唯一的真实误差。 |

### 复算最新两篇

在仓库根目录运行，只需 Python 3.12 标准库。

~~~sh
python verify/independent_20261231/run_checks.py --group core
~~~

[完整复算指南](verify/independent_20261231/README.md)列出 39 个 Python 脚本、2 个 JavaScript 附录和 1 个独立的 C++/GMP 对照程序。页首徽章对应早期工作流。各稿尚待独立数学审阅。

### 历史档案

- [12 月 27–28 日的 22 篇研究稿](overview/RESEARCH_20261227_28.md)涵盖 Jacobi 特征和、SAC 条件性结果与有理提升。[复算说明](verify/independent_20261228/README.md)
- [12 月 26 日及更早的独立研究](overview/F105_F129_INDEX.md#independent-notes)涵盖移位素因子、20 段上界及其有限证书依赖。
- [F105–F129 研究稿与复算档案](overview/F105_F129_INDEX.md)含 F121 素数窗口和 F129 两行积分法。
- [F1–F104 全景综述](overview/RESEARCH_OVERVIEW.md)及下方各节介绍早期算术张量几何研究。

---

## 核心成果总览（五大专题，F1–F104）

全部 104 项阶段成果按数学逻辑归并为五条主线（完整技术综述见 [`overview/RESEARCH_OVERVIEW.md`](overview/RESEARCH_OVERVIEW.md)）：

| 专题模块 | 覆盖编号 | 代表性核心定理与数据 | 适用边界与剩余障碍 |
| :--- | :--- | :--- | :--- |
| **一、一维超几何核与局部同余格奠基** | F1–F53 | 建立基础积分三元组 $P=(1-w)^m Q + w^A E$ 的精确求值格指数公式（F50）、两段素数幂刻画与单变量有效距离分析。 | 单变量核撞上经典 $\approx 0.58077$ 壁垒。 |
| **二、算术张量格与高重根障碍** | F54–F66, F75, F82 | 合并参数后在 $[x_n, x_n+(3/4)^n]$ 上统一构造指数级小二次式（$n \ge 1.2\times 10^{10},\ s\ge 0.1964M$，范数 $< e^{-0.000075M}$）；$k=256$ 高阶张量将独立小多项式数量推进至 **169 条**（$< e^{-29M}$）与 **191 条**（$< e^{-0.011M}$）；证明反例必诱发 **76 重**（单条）与 **37 重**（129+ 条）共同整数根；证明单重素因子处完整合并张量格与原乘积格局部完全重合（F82）；给出 $2$-同源 Frey 曲线判别式与实周期判据（F66）。 | 假想整数根处的非消失性尚未解决；单靠体积与消失阶无法导出矛盾。 |
| **三、两段同余连分数判据与小分母排除** | F67–F74, F76 | 对 $\xi = ((3/2)^n - b)/P$ 建立连分数双向判据与跳跃条件 $q \mid P,\ q'/q > e^{0.00167M}$；无条件严格排除小分母端，证得反例须满足 $q > e^{0.43164M} > P^{0.501} > \sqrt{P}$（$v_2(Y)/n \ge 0.1932$ 时提高至 $e^{0.64572M}$）；保留素因子分布后候选约数占比 $\lvert\mathcal{D}\rvert/\tau(P) < 10^{-465000}$（纯约数计数，非概率）。 | 当 $q = P$ 时额外整除因子退化为 $1$；原格第 151 层换向是反例的必要结果。 |
| **四、参数微分理论、模 $p^2$ 检验与二进制进位** | F77–F81 | 证明完整格不存在统一的额外模 $p^2$ 线性约束（F77）；用 Möbius 变换证明保幂导数永远落回旧格（F78）；给出普通微分对张量格局部指数的精确降阶公式 $v_p(I^{(\ell)}) = (r-\ell)_+((r-\ell)_++1)/2$（F79）；在 $n=39, 63$ 打破共同根障碍补出第三条独立小二次式（F80）；建立 NAF 零段与逆向进位约束并完成至 $10^5$ 统计检验（F81）。 | 普通微分在假想整数根（$q=1$）处仍受整值性壁垒 $\lvert H(Y)\rvert \ge 1$ 限制。 |
| **五、双变量有理核、多极点正定构造与平方和约分** | F83–F104 | 用 367 个参数矩形严格排除 $(u-v)^{2h}$ Selberg 核在 $[x, x+0.581^n]$ 的可行性（F83–F84）；完整分类 $1/(C-uv)$ 单极点消元（F85）；发现六/五/四极点（$135, 153, 189, 2601$）及有理三极点精确对数消元，证得**全实轴严格正定性**（解决该族非零性），额外约分门槛连续降至 $9.991n \to 8.043n \to 6.739n \to 6.643n$ 位（最优 $\beta_* \approx 0.381776$）；证明 $3, 7, 11, 17$-进无限序列精确分母公式及 $n > 1.2\times 10^{10}$ 多素数同时赋值；建立相邻积分平方和约分界、结式候选唯一性与 24 组有限排除证书（F102–F104）。 | 彻底排除实根后，高度账单仍为正（四极点 $6.643n$ 位；平方和在 $(0.838, 0.338)$ 未约分门槛为 $0.3108n$ 位）。 |

---

## F1–F104 复算指南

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

## F1–F104 分阶段复核清单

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
