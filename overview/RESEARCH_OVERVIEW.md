# Waring's Floor Problem via Arithmetic Tensor Geometry: Panoramic Technical Overview (F1–F104)

# 华林取整问题的算术张量几何研究全景总览（F1–F104）

**Author / 维护者**: `Essay-cyber`  
**Date / 日期**: 2026-12-21  
**Repository / 仓库**: `https://github.com/Essay-cyber/3n-2n-open-problem`

---

## English Abstract

This document synthesizes the entire 104-result research program (**F1–F104**) investigating Waring's floor conjecture:
$$\left\lfloor \frac{3^n - 1}{2^n - 1} \right\rfloor = \left\lfloor (3/2)^n \right\rfloor \qquad (\forall n \ge 2),$$
which is equivalent to asserting that the interval $[x_n, x_n + L_n]$ with $x_n = (3/2)^n$ and $L_n = (3/4)^n$ contains no integer.

**Status**: The conjecture remains **unproved**, and the classical unconditional effective distance base for $\|(3/2)^n\|$ ($\approx 0.58077$) is **not improved**. What this program establishes is a systematic, machine-audited map of:

1. **Exact local congruence structures** of one-variable hypergeometric integral lattices and their multivariable tensor products (**F1–F66, F75, F82**);
2. **Continued-fraction jumping criteria and unconditional exclusion of small denominators** ($q > e^{0.43164M} > P^{0.501} > \sqrt{P}$, surviving divisor fraction $< 10^{-465000}$), pinpointing the exact large-denominator barrier at $q = P$ (**F67–F74, F76**);
3. **Differential operators on arithmetic tensor lattices** — showing that power-preserving derivatives return to the original lattice while ordinary differentiation drops local prime indices quadratically via the Euler operator $T\partial_T$, alongside mod-$p^2$ impossibility and binary NAF carry constraints (**F77–F81**);
4. **Bivariate rational kernels, multi-pole strictly positive quadratic constructions, and sums-of-squares reductions** — resolving the non-vanishing obstruction completely via strict positivity on $\mathbb{R}$ and lowering the extra arithmetic cancellation threshold from $9.991n$ down to $6.643n$ bits (4-pole at $\beta_* \approx 0.381776$) and $0.3108n$ bits unreduced (adjacent-row sums of squares), while proving exact $p$-adic denominator formulas on infinite families (**F83–F104**).

Every quantitative bound and finite certificate in this overview is backed by standalone, zero-dependency exact integer / rational-interval verification scripts under `verify/`.

---

## 一、问题等价形式与核心参数体系

对任意整数 $n \ge 2$，记 $x = (3/2)^n$，$L = (3/4)^n$，$Y_n = \lceil x \rceil$。因为 $(3^n - 1)/(2^n - 1) > x$ 且 $3^n/2^n \notin \mathbb{Z}$，原等式在 $n$ 处失效当且仅当
$$2^n Y_n - 3^n \le Y_n - 1 \iff Y_n - x < L.$$
又因 $4^n(x+L) = 6^n + 3^n$ 为奇数，右端点 $x+L$ 绝非整数，故原猜想精确等价于：
$$[x, x + L] \cap \mathbb{Z} = \varnothing \qquad (\forall n \ge 2).$$

若能对某个指标 $n$ 构造非零整系数多项式 $G \in \mathbb{Z}[T]$，同时满足：
1. **区间小范数**：$\|G\| = \sup_{0 \le u \le 1} |G(x + Lu)| < 1$；
2. **区间非消失性**：$G$ 在 $[x, x+L]$ 内没有整数根；

则可立刻排除该指标的反例。整套 F1–F104 研究围绕这两项条件的协同博弈展开。

在统一大指标定理中，通常取 $n \ge 1.2 \times 10^{10}$，$M = \lfloor n/3 \rfloor - 1 \ge M_0 = 3{,}999{,}999{,}999$，外层主参数带为
$$\beta = B/M \in [0.4729, 0.4732], \quad J = 2B,\quad D = M - B,\quad m = M + 1,\quad A = J + D,\quad N = J + B + D,$$
以及 $R = 2^{n-3m},\ S = 3^{n-2A}$。所有显式素数估计均依赖 Büthe（2018，定理 2）与 Broadbent 等人（2021，推论 15.1）对 Chebyshev 函数 $\psi(X)$ 的有效界。

---

## 二、五大研究主线全景汇总

### 主线一：一维超几何核、精确求值指数与经典壁垒（F1–F53）

对次数至多 $s$ 的有理权重 $W(t) \in \mathbb{Q}[t]$，定义三元组 $\mathcal{P}_w(W) = (P, Q, E)$：
$$P(w) = \int_0^1 t^{J-1}(1-t)^B(w-t)^D W(t)\,dt, \qquad P(w) = (1-w)^m Q(w) + w^A E(w).$$
在 $w = 9$ 处生成仿射线性式 $F(T) = (-1)^m R E(9) T + S Q(9)$。

- **F1–F49**：系统确立了单变量欧拉积分在实位鞍点与 $p$-进双进位约分之间的精确平衡，复现并精细刻画了单变量超几何核在 $0.58077^n$ 附近的结构壁垒，同时给出了奇数端点传递规律与高权重聚集障碍的严格边界修正。
- **F50–F53（精确求值指数与两段同余）**：证明了整系数三元组空间 $\mathcal{K}_s$ 在 $w=9$ 处的求值格指数 $I_s = [\mathbb{Z}^2 : \Lambda_s]$ 可由每个素数幂 $q = p^a \le N$ 的进位剩余类分支（或等价循环区间交叠数）精确给出；在主参数带内，所有命中素数幂精确落入两段区间 $\mathcal{U}, \mathcal{V}$，给出显式模 $p$ 线性同余约束。

---

### 主线二：参数合并算术张量格、高重根障碍与 Frey 曲线（F54–F66, F75, F82）

为突破单变量线性格 $\mathcal{B}$ 在低权重下体积过大（$\ln \rho_0 / M > 0.22$）的限制，采用**先保留多变量积分、合并参数 $w_1 = \cdots = w_k = w$ 后再检验整系数性**的算术张量构造。

- **F54–F57（二变量合并与整段小二次式）**：构造 $\Gamma = \mathcal{B}^2 + \mathcal{A}\mathcal{C}$ 及其可计算子格 $\Gamma_* = h\mathcal{B}\mathcal{C}$。在 $n \ge 1.2\times 10^{10}$、取不小于 $0.1964M$ 的最小奇数 $s$ 时，统一证得存在非零二次整系数多项式 $G$ 满足
  $$\deg G \le 2, \qquad \max_{Y \in [x, x+L]} |G(Y)| < e^{-0.000075M}$$
  （$s \approx 0.2M$ 时指数改善至 $e^{-0.0112M}$）。在 $n = 1887, 3003, 6003$ 上独立验证得到 9 条有理不可约小二次式（每组至少一条判别式为负），而同参数下原单变量格连一条非零小式都没有。
- **F58–F62（高阶张量与共同高重根定理）**：
  - 证实 F57 的商式上界对任意整数自动成立，不能单独导出矛盾（F58）；
  - 在 $s \approx 0.219M$ 统一得到两条独立小二次式，并以绝对误差 $< e^{-0.0022M}$ 精确夹逼第三相继极小值 $\lambda_3$，同时发现 $n=39, 63$ 两个体积小于 1（$n=63$ 时 $V_* \approx 0.4598$）却缺失第三条小式的算例（F59）；
  - 将构造推广至 $k$ 变量嵌套乘积格 $\Gamma_k$（直至 $k=256$），利用跨导微分算子 $(\partial_X \partial_{Z'} - \partial_Z \partial_{X'})^{2j}$ 建立首个非零系数的嵌套格整除性（F60–F62）。当 $k=256,\ \sigma=0.1964$ 时，若存在反例 $Y$，必出现一条至少 **76 重根** 的极小多项式以及 129 条至少 **37 重根** 的独立小多项式。
- **F63–F65 & F75（独立条数跃升与消失子格诊断）**：
  - 逐阶计算消失子格首项步长与体积，发现即使在最小反例假设下也能构造 139 条具至少 118 重共同根、范数 $< e^{-56.194M}$ 的独立小式，从而严格否定了“仅靠高重根子格体积与维数计数排除反例”的路线（F63–F64）；
  - 借助张成引理与沿唯一公共有理方向的逐阶格行补入（F65），再结合双积分行列式下界反馈（F75），在 $k=256,\ \sigma=0.1964$ 下将无条件独立小多项式条数从 129 条连续推升至 **154 条 $\to$ 168/169 条**（范数 $< e^{-28.994M}$ / $e^{-29M}$）以及 **191 条**（范数 $< e^{-0.011M}$）。
- **F66（$2$-同源 Frey 曲线与实周期条件判据）**：针对最小反例 $a + 3^n = 2^n Y$ 构造同导子 $N = \operatorname{rad}(abc)$ 的两条最小乘法约化 $2$-同源曲线 $E_1, E_2$，证得 $\Delta_2 / \Delta_1 = 16b^2/(ac) > 2^{n+3}$、$\log \Delta_2 - 7\log N > 0.222n - 16$，以及实周期下界 $\log \Omega_1^{-1} - \frac{2}{3}\log N > 0.0086n$（$n \ge 1.2\times 10^{10}$）。
- **F82（完整合并张量格的局部极限）**：证明在基础格指数满足 $v_p(I) \le 1$ 的所有单重素因子处，合并参数后的完整有序张量格 $\mathcal{H}$、对称系数格 $\mathcal{S}$ 与原乘积格 $\Gamma$ 局部完全一致（$\Gamma_{(p)} = \mathcal{H}_{(p)} = \mathcal{S}_{(p)}$），额外增益被严格锁死在重复素因子处的 $O(\sqrt{M}\log M)$ 低阶项内。

---

### 主线三：两段素数同余连分数判据与小分母严格排除（F67–F74, F76）

- **F67–F70（全链两段刻画、权重恒等式与分辨率诊断）**：将 $k=256$ 全链 256 层的局部条件统一为两段显式区间，区分原格（前 150 层、93 个不同格强制共线）与去掉 $2,3$-进约束的辅助格（前 167 层小面积）；导出中心化单层双向判据；并证明前 150 层共线与原权重不等式即使将区间放宽至 $e^{0.000020M}L$（纯共线至 $e^{0.000447M}L$）仍自动成立，因此不适合作为精确定位端点的单点目标。
- **F71（连分数双向判据）**：取第 167 层辅助格的平方自由模数 $P = P_{167}$（$0.860801 < \log P/M < 0.861371$）与由两段同余 $9^c 2^n b \equiv (9^c - 1) 3^n \pmod p$（$c=1,2$）确定的唯一剩余类 $b$，考察 $\xi = (x - b)/P$。设 $p/q$ 为最后一个分母不超过 $P$ 的标准收敛分数，$p'/q'$ 为下一项，则
  $$[x, x+L] \cap \mathbb{Z} \ne \varnothing \iff q \mid P,\quad 0 < \frac{p}{q} - \xi \le \frac{L}{P},$$
  反例必然迫使 $q \mid P$ 且 $q'/q > e^{0.00167M}$。
- **F72–F74（无条件排除小分母端与约数计数上界）**：另取独立参数的相邻双积分整数式 $Z_0, Z_1$，利用其与 $P$ 在同段素数 $W \mid P$ 上共享模 $W$ 零点 $b$ 带来的额外公因子 $\gcd(W, Y-b)$，在 $n \ge 1.2\times 10^{10}$ 下无条件证得：
  $$q_Y \le e^{0.43164M} \implies |Y - x| > \frac{L e^{0.43164M}}{q_Y}.$$
  由此彻底排除小分母区域，迫使任何反例满足
  $$q = q_Y > e^{0.43164M} > P^{0.501} > \sqrt{P}$$
  （当 $v_2(Y)/n \ge 0.1932$ 时进一步抬升至 $e^{0.64572M}$）。更强地，真正须超过阈值的是 $\gcd(q, W)$；通过 Chernoff 界对平方自由约数等权计数，满足该必要条件的候选约数占比满足
  $$\frac{|\mathcal{D}|}{\tau(P)} < \exp\!\left(-\frac{0.006113M}{\log(2M)}\right) < 10^{-465000}.$$
- **F76（大分母壁垒精确定位）**：当 $q = P$（即 $d = P/q = 1$）时，额外因子 $\gcd(W, Y-b)$ 退化为 $1$，且证明在最小反例与 $d \le e^{0.0012M}$ 下，原格第 151–187 层必然离开 $T-Y$ 方向（即第 151 层换向是反例的必然现象，无法用于排除反例）。

---

### 主线四：参数微分理论、模 $p^2$ 检验与二进制进位自动机（F77–F81）

- **F77（模 $p^2$ 超同余排查）**：由 $v_p(I_s) = 1$ 严格证明完整积分格不存在统一的、系数不全被 $p$ 整除的额外模 $p^2$ 线性同余约束；五组常权样本的 Frobenius 比值比对亦全部为 0 命中。
- **F78（保幂导数回格定理）**：对常权行导出精确二阶 Picard–Fuchs 微分方程与恒非零的保幂 Wronskian；对任意变号权重行，通过保持 $0,1$ 不动的 Möbius 变换 $\phi_z = \frac{(1-z)w}{1-wz}$ 与 Kummer 二项式赋值证明了保幂高阶导数 $(L_r / L_{\min(r,s)}) V_r^*(9)$ 永远落回原格 $\Lambda_s$。
- **F79–F80（普通微分降阶公式与打破 $n=39, 63$ 共同根）**：证明对好素数 $p > \max(k, 5),\ p \nmid 8A - 9m$，加入至多 $\ell$ 阶普通参数导数局部等价于施加欧拉算子 $\mathcal{E} = T\partial_T$，将局部指数精确降至
  $$v_p([\mathbb{Z}^{k+1} : \Gamma^{(\ell)}]) = \frac{(r-\ell)_+((r-\ell)_+ + 1)}{2}.$$
  利用平移格极小化，在 F59 原格缺失第三条小式的两个算例中成功补出第三条独立小二次式：$n=39$ 范数从下界 $2.63$ 降至 **$0.406406$**，$n=63$ 从 $2.77$ 降至 **$0.448059$**（均通过独立 BigInt 证书核验）。同时明确了 $q=1$ 假想整数根处的整值性壁垒 $|H(Y)| \ge 1$。
- **F81（二进制 NAF 零段与逆向乘三约束）**：反例迫使 $3^n$ 二进制第 $r$ 至 $n-1$ 位全为 `1`（约 $0.415n$ 个连续 `1`），在非相邻形式（NAF）下形成至少 $[r+1, n)$ 的全零断层；对最小反例建立逆向乘三取整约束，并完成至 $n \le 10^5$ 的全整数位串统计（最长贴边连续 `1` 仅 17 位）。

---

### 主线五：双变量有理核、多极点严格正定构造与平方和约分（F83–F104）

为从根源上消除“共同整数根”隐患，转向构造**全实轴严格正定**的整系数辅助二次式 $G(T)$，将问题完全转化为**单条式子的区间范数控制**。

- **F83–F84（Selberg 双重积分排除定理）**：对权重 $(u-v)^{2h}$ 与显式约分，通过 367 个闭矩形的区间算术证书，严格证明对任意 $h \ge 0$，所得二次式在 $[x, x+0.583^n]$（$n \ge 1.2\times 10^{10}$）与 $[x, x+0.581^n]$（$M \ge 10^{17}$）上范数恒严格大于 1（大 $h$ 时收紧至 $0.5805^n$）。
- **F85（单极点有理核 $1/(C-uv)$ 分类定理）**：精确写出矩形积分中的 $\operatorname{Li}_2$ 与 $\log$ 系数，证明逐项消去特殊函数等价于 $H(X, C) = \mathcal{D}_C R(X)$，且一旦消去即严格退回多项式权重积分；同时给出高次极点 $(C-Y)^m$ 的径向降阶公式。
- **F86–F96 & F99–F100（多极点精确对数消元、全实轴正定性与最优比例）**：
  - 绕开单极点退化，利用对数的乘法恒等式构造跨极点核 $K(u, v) = -\sum \epsilon_c H_C(u+v)/(C - uv)$，相继发现**六极点**（$\{100,141,209\} - \{113,114,235\}$）、**五极点**（$\{99,352,441\} - \{121,144\}$）、**四极点**（$C=9c,\ c\in\{15,21,289\} - 2\cdot\{17\}$）以及**有理三极点**族（如 $k=21$ 给出 $c \in \{324/35, 189/19, 21\}$）。
  - 证明六/五/四极点与有理三极点在主参数带内均满足 $\partial_u \partial_v \ln K > 0$（全正性 $\text{TP}_2$），从而 $P > 0,\ PR > Q^2$，**辅助二次式在整个实轴 $\mathbb{R}$ 上严格为正，彻底消除共同根障碍**（不再需要 $b$ 为偶数）。
  - 确定四极点一维参数族的唯一最优比例 $\beta_* \in (0.381775843, 0.381775844)$（满足 $h_+ - h_- = 3$）。各构造在统一通分下的**额外约分门槛 $\Gamma$**（二进制位数 $/n$，目标 $<0$）演进如下：

| 构造方案 | $\beta$ | 固定分母代价 $\delta$ | 额外约分门槛 $\Gamma$（位 $/n$） | $n=669$ 实测 $\lfloor \log_2 \|G\| \rfloor$ |
| :--- | :---: | :---: | :---: | :---: |
| 六极点整数核（F86） | $0.473$ | $13.549730$ | $9.991277$ | $6574$ |
| 五极点整数核（F87–F91） | $0.473$ | $11.591372$ | $8.042805$ | $5273$ |
| 有理三极点 $k=21$（F93, F99） | $0.473$ | $10.163320$ | $9.114857$ | $6008$ |
| 四极点整数核（F93–F96） | $0.473$ | $9.659656$ | $6.738685$ | $4413$ |
| **优化后四极点整数核（F99–F100）** | **$0.381776$** | **$9.378041$** | **$6.642953$** | **$4355$** |

- **F92, F97–F98, F101（无限序列精确 $p$-进分母公式与多素数同时赋值）**：
  - 证明五极点两条无限序列的精确 $7$-进、$11$-进分母公式（F92），并在三个 $n > 2.75\times 10^{10}$ 的大指标上证得 $7, 11, 13$-进分母同时达到上界（F97）；
  - 证明四极点一条无限序列的精确 $3$-进分母公式及 $n = 1.845\times 10^{11}$ 处 $3, 17$ 同时赋值（F98）；
  - 证明四极点三条无限序列（含贴近 $\beta_*$ 的序列）上三个积分**同时精确达到 $17$-进分母上界** $v_{17}(E_{\min}) = 4b_0 17^s + 2s$，表明低分母多项式修正无法抵消该障碍（F101）。
- **F102–F104（相邻积分线性式平方和的约分壁垒与结式唯一性）**：
  - 对两条相邻常权积分线性式 $Z(T)$ 的任意非奇异整数混合 $G_U(T) = \|U Z(T)\|_2^2 / h$，证得可约去的素数仅限于 $2$ 与 $p \equiv 1 \pmod 4$ 的一次进位素数（$h \mid R q^2$），从而在 $(j, \beta) = (0.764, 0.382)$ 处严格排除充分大 $n$ 下所有 $|\det U| \le 2^{0.0474n}$ 的整数混合（F102–F103）；
  - 借助二次型格 $\mathcal{L}$ 上的结式引理 $\operatorname{Res}(\widehat{F}_1, \widehat{F}_2) \in (\rho^4/R^3)\mathbb{Z}$，证明在指定 $q \le Q$ 范围内成功的本原正定二次式**至多只有一个**，并生成覆盖 $n \le 3003$ 的 24 组有限排除证书（F104）；
  - 给出 $(0.838, 0.338)$ 处未约分平方和的范数指数为 **$0.3108n$ 位**，显著低于四极点核，但仍严格为正。

---

## 三、核心结构认识与后续开放方向

纵观 F1–F104，现有基于一维欧拉积分核 $f(t) = t^a(1-t)^b(9-t)^d$ 的体系呈现出清晰的对偶格局：

- **非正定张量格路线（F54–F82）**能将多项式范数轻松压至 $e^{-56M}$，却面临高重共同整数根与 $q = P$ 大分母退化两道硬墙；
- **全实轴严格正定路线（F83–F104）**彻底终结了共同根消失隐患，却将难度全部转移到了本原整数高度（多极点 $+6.643n$ 位，平方和 $+0.311n$ 位）。

后续值得推进的开放问题包括：
1. **终结平方和格 $\mathcal{L}$ 的低 $\beta$ 体积区检验**：测试 $\mathcal{L}$ 体积 $<1$ 参数区（如 $(j,\beta) \approx (0.60, 0.10)$）中实际最短向量究竟是正定型还是不定型；
2. **探索超越单变量核的高维超几何对称群**：构造带有真正多变量独立周期与高维 Weyl / 置换群对称性（Rhin–Viola / Zudilin 型）的新积分核，以首先打破 $\|(3/2)^n\|$ 的 $0.58077$ 无条件有效底数为阶段目标；
3. **跨积分 $p$-进分母抵消与公共分子 $h_0$ 理论**：刻画双变量有理核积分三元组中公共分子 $h_0$ 的精确增长阶。
