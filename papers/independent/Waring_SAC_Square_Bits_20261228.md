# 华林取整问题中平方记录的多段读位定理

研究续稿 · 2026 年 12 月 28 日 · 待独立审阅

**主要结果。** 前稿找到了平方记录中能区分候选的一段连续二进位。现在允许读位位置随 n 改变，分成任意固定上限的若干段。分界由候选总数的二进对数决定。

```math
\eta=\tfrac45\log_2(3/2)-\log_2(4/3)-\tfrac1{20}=0.002932501298\ldots
```

若读位总数比 ηn 少一个固定的线性量，在下述低位范围内，每种模式都对应指数多个候选。加入两个 F121 素数窗口的规避条件，仍能保留几乎全部匹配者。若读位总数比 ηn 多一个固定的线性量，先检查高位，任何符合条件的位段都能给出唯一性。

结果针对同一个 n 下的替代分子。没有对 n 求平均，也没有证明真实记录避开了候选集。证明用到多处子空间定理，未给出实用起点，也未决定分界附近次线性宽度内的行为。

## 1　取整与候选

沿用《华林取整问题中相邻指标的定量分离与远端取整值的识别能力》第 6.1 节。记

```math
H=3^n,\quad Q=2^n,\quad x=H/Q,\quad Y_j=\lceil(3/2)^j\rceil,\quad Y=Y_n,\quad A=QY-H .
```

原等式 ⌊(H−1)/(Q−1)⌋ = ⌊x⌋ 失败等价于 A ≤ Y−1，即 A < x。置

```math
T=\lceil n/10\rceil,\quad L_j=\lceil j\log_3(4/3)\rceil,\quad
K=T+L_{n-T},\quad h=\lfloor n/20\rfloor,\quad D=2^h3^K .
```

考虑候选集

```math
\mathcal C=\{a\in\mathbb Z:0<a<x,\quad a\equiv QY\pmod{3^K},\quad a\equiv-H\pmod{2^h}\}.
```

两条同余合起来是 a ≡ A (mod D)。写 a = a₀+Dk，其中 a₀ 是 A 模 D 的最小非负余数，也可由两条同余算出。每个候选对应 X = QY−a。将平方记录定义到所有 0 < a < Q。

```math
B(a)=Y^2-\lceil(X/Q)^2\rceil
     =\left\lfloor\frac{2Ya}{Q}-\frac{a^2}{Q^2}\right\rfloor,\qquad
 B_{\rm true}=B(A)=Y^2-Y_{2n}.
```

引入线性间距 β 和实数范围 W。

```math
\alpha=\frac{2H}{Q^2},\quad
 \beta=\alpha D=\frac{3^{n+K}}{2^{2n-h-1}},\quad W=\alpha x=2(9/8)^n,\quad R=\lfloor\log_2 W\rfloor.
```

由 K ln 3 = n ln(4/3) + 2T ln(3/2) + O(1)，有

```math
\frac{W}{\beta}=\frac{x}{D}=2^{\eta n+O(1)},\quad
 |\mathcal C|=x/D+O(1),\qquad R=0.1699250014\ldots\,n+O(1). \tag{1}
```

**精确线性化。** 记 y(a) = αa。代入 Y = x+A/Q 便有

```math
B(a)=\lfloor y(a)+e(a)\rfloor,\quad e(a)=a(2A-a)/Q^2 . \tag{2}
```

无需假设原题失败。对短候选，|e(a)| < 2x/Q。对全部 0 < a < Q，利用 a(2A−a) = A²−(A−a)² 可得 |e(a)| < 1。短候选的记录小于 W+2x/Q。为避免假设 W 离下一个 2 的幂有多远，统一取

```math
0\le B(a)<2^{R+2}\qquad(a\in\mathcal C). \tag{3}
```

二进位从最低的第 0 位开始。取 s 个不交位段，第 i 段规定一个整数 mᵢ。

```math
\begin{gathered}
0\le p_1<q_1\le p_2<q_2\le\cdots\le p_s<q_s,\quad w=\sum_{i=1}^s(q_i-p_i),\\
\lfloor B/2^{p_i}\rfloor\bmod 2^{q_i-p_i}=m_i,\qquad 0\le m_i<2^{q_i-p_i}.
\end{gathered}
```

## 2　位数与可区分性

**定理 1。** 固定正整数 s₀ 与 ε > 0。设 1 ≤ s ≤ s₀，qₛ ≤ R，w ≤ (η−ε)n。对任意指定模式，短候选中匹配并且 B(a) < 2ᴿ 的数量为

```math
\frac{2^{R-w}}{\beta}\big(1+O(2^{-\delta n})\big), \tag{4}
```

其中 δ > 0 只需依赖 s₀ 与 ε。此计数为去掉记录上限后的下界。特别地，只看真实记录的相应位段，无论原题在 n 是否成立，都有指数多个匹配者。

还可加入 k ≡ k₀ (mod m)。若正整数 m 满足

```math
w+(s+1)\log_2 m\le(\eta-\varepsilon)n, \tag{5}
```

则 (4) 的主项除以 m，统一相对误差仍指数小。m 无需与 D 互素。

**定理 2。** 仍固定 s₀ 与 ε，设 1 ≤ s ≤ s₀，qₛ ≤ R+2，w ≥ (η+ε)n。对充分大的 n，任意这样选出的位段在短候选集上都构成单射。以 π 表示这些位的读取，则

```math
A<x\ \Longleftrightarrow\
 B_{\rm true}<2^{R+2}\ \text{且}\ \exists a\in\mathcal C:\ \pi(B(a))=\pi(B_{\rm true}). \tag{6}
```

若匹配，必有 a = A。这包括将全部指定位移到最低端的情形。证明需要先检查高位。第 6 节还会处理中心误差大于 x/2 的特殊要求。

## 3　排除异常短线性形式

**引理 3。** 固定 s₀ 和 ξ > 0。对充分大的 n，任取 1 ≤ s ≤ s₀、0 ≤ qᵢ ≤ n，以及整数 d 和 vᵢ，若 0 < |d| ≤ 2ⁿ，|vᵢ| ≤ 2^(2n)，则

```math
\frac{\left|\beta d-\sum_{i=1}^s2^{q_i}v_i\right|}{\beta}
                     \prod_{i=1}^s\max(1,|v_i|)>2^{-\xi n}. \tag{7}
```

**证明。** 置

```math
P=2n-h-1,\quad M=n+K,\quad X_0=3^M d,\quad X_i=2^{P+q_i}v_i,\quad L(X)=X_0-\sum_{i=1}^sX_i .
```

取无穷处、2 处和 3 处的通常归一化。反设有无界的例外指标，先固定 s，再取包含无界指标的例外向量的最小维有理线性空间 U。

任何在 U 上恒成立的有理系数关系都不能含有非零的 X₀ 系数。否则清分母后有固定整数 c₀ ≠ 0，使 2ᴾ 整除 c₀ 3ᴹ d。但 |c₀d| ≤ |c₀|2ⁿ < 2ᴾ 对充分大的 n 成立，矛盾。这一步也保证 L(X) ≠ 0。

因此可从正下标中选出一个集合 I，使 X₀ 和这些下标对应的坐标成为 U 的一组坐标。每个未选坐标只用选中的正下标坐标表示。在新坐标中 L 的 X₀ 系数仍为 1。若 I 为空，其余坐标全为零，(7) 显然成立。

在无穷处使用 L 和各选中的正下标坐标，在 2 处与 3 处使用全部选定坐标。各处形式线性独立且系数固定，输入均为整数。绝对值乘积至多

```math
|L(X)|3^{-M}\prod_{i\in I}|v_i|
 \ \le\ \frac{\left|\beta d-\sum_i2^{q_i}v_i\right|}{\beta}
                       \prod_{i=1}^s\max(1,|v_i|).
```

第一步用 |X₀|₃ ≤ 3⁻ᴹ、|X₀|₂ ≤ 1 及 |Xᵢ| |Xᵢ|₂ |Xᵢ|₃ ≤ |vᵢ|。对例外点，这个乘积至多为 exp(−ξn ln 2)。坐标最大绝对值不超过 2⁶ⁿ，并因 X₀ 而趋于无穷。取指数 ξ/7，按多处子空间定理的有理整数形式，所有例外点落入有限个真子空间。拉回 U 即与最小维数矛盾。

此处不可省去对异常子空间的处理。所用外部定理见 F. Zerbini, [The dominant root assumption in problems with linear recurrences](https://www.math.u-bordeaux.fr/~ybilu/algant/documents/theses/zerbini.pdf#page=18)，2013 年，推论 1.2.1。

## 4　把读位转换为格点

先证一个略广的版本。取 P₀ 为 R 或 R−2，qₛ ≤ P₀，取 C 为 2 的 P₀ 次幂的非负整数倍，使 [C,C+2^(P₀)) 包含在 [0,W] 内。置

```math
U=\sum_i m_i 2^{p_i},\quad
 G_i=2^{p_{i+1}-q_i}\ (i<s),\quad G_s=2^{P_0-q_s}.
```

一个实数 z 的下取整在该区间内并具有指定模式，当且仅当它可写成

```math
z=C+U+\sum_i 2^{q_i}v_i+u,\qquad
 0\le u<2^{p_1},\qquad 0\le v_i<G_i,\quad v_i\in\mathbb Z . \tag{8}
```

其中 u 为实数。分解唯一，因为 vᵢ 记录各未指定的高位和间隙，u 是最低段以下的整数位及小数部分。允许 Gᵢ = 1。

取 l = s+1，用整数 k 和各 vᵢ 生成满秩格。其三角行列式直接给出余体积。

```math
\mathcal L=\left\{\left(\frac{\beta k-\sum_i2^{q_i}v_i}{2^{p_1}},
       \frac{v_1}{G_1},\ldots,\frac{v_s}{G_s}\right)\right\},
 \qquad\Delta=\det\mathcal L=\frac{\beta}{2^{P_0-w}}. \tag{9}
```

因 y(a) = αa₀+βk，忽略误差时，(8) 对应把格的第一坐标平移 (αa₀−C−U)/2^(p₁) 后落入半开单位立方体。给 k 加一个模 m 的条件时，格改为指数 m 的子格的平移，该子格包含 m 倍的原格。

### 4.1　最短向量与覆盖

写 H₀ = log₂(1/Δ)。先假设 H₀ 至少线性增长，并且每个 log₂ Gᵢ 都不小于 (H₀+ξn)/l，其中 ξ > 0 固定。充分大时，以最大范数计算的第一极小值满足

```math
\lambda_1(\mathcal L)\ge z_*=(\Delta\,2^{-\xi n})^{1/l}. \tag{10}
```

反设有非零格向量的范数 z < z∗。只需处理 z < 1/(2s+2)。若 k = 0，取最大的 j 使 vⱼ ≠ 0，则

```math
2^{q_j}\le\left|\sum_i2^{q_i}v_i\right|+
 \sum_{i<j}2^{q_i}|v_i|\le z\left(2^{p_1}+\sum_{i<j}2^{p_{i+1}}\right)
 \le sz2^{q_j},
```

矛盾。因此 k ≠ 0。范数界给出 |vᵢ| ≤ zGᵢ 和 |βk| ≤ (s+1)2^(P₀)，引理 3 的高度条件成立。由间距假设 z∗Gᵢ ≥ 1，即使 vᵢ 为零，也有 max(1,|vᵢ|) ≤ z∗Gᵢ。因此 (7) 左端至多为

```math
\frac{z_*^l 2^{p_1}\prod_iG_i}{\beta}=\frac{z_*^l}{\Delta}=2^{-\xi n},
```

矛盾，故 (10) 成立。

我们用一个初等格点事实。维数为 l 的格中有 l 个线性独立向量，最大范数均不超过

```math
C_l\Delta/\lambda_1^{l-1}.                    \tag{11}
```

将边长 V 的立方体在格的基本区域上平移取平均，平均格点数为 Vˡ/Δ，这是把基本区域的各平移拼成全空间再积分得到的。取 V 略大于 Δ^(1/l) 即得 λ₁ ≤ Δ^(1/l)。若某个立方体的格点皆在低一维的仿射空间内，沿这个空间以各点为中心作半径 λ₁/2 的欧氏球，内部不交。比较体积，点数至多 (1+2√l V/λ₁)^(l−1)。令 V=CₗΔ/λ₁^(l−1)，Cₗ 充分大，则这个界小于平均值。于是某个立方体内存在 l+1 个仿射独立的格点，取差即得 (11)。

将这组向量乘 m，便在满足 k ≡ 0 mod m 的子格中得到 l 个独立向量。由 (10)、(11)，它们张成的平行多面体最大范数直径至多

```math
E_l=O_l\left(m 2^{-H_0/l+(l-1)\xi n/l}\right).          \tag{12}
```

若 Eₗ=o(1)，任意平移的单位立方体中的格点数，在 k ≡ k₀ mod m 条件下等于 (1+Oₗ(Eₗ))/(mΔ)。上述独立向量未必是指定子格的基。对它们生成的更小子格的每个陪集用平行多面体铺空间，分别用盒子向内、向外加厚 Eₗ 后的体积夹住点数乘以该小子格的行列式，再对陪集求和。第一坐标额外收缩或扩大 O(ω) 时，相对误差增加 Oₗ(ω)。

令 ω=2(3/4)^n。将线性化后的第一坐标限制在 [ω,1-ω)，则自动有 0<y(a)<W，故 0<a<x，再用 (2) 可知实际候选记录命中。反过来，每个命中的候选都给出第一坐标在 [-ω,1+ω) 内的一个格点。其余坐标仍取 [0,1)。内盒中的不同格点给出不同 k，这来自 (8) 的唯一性。

### 4.2　任意间距的处理

直接把 (10) 用于很短的间隙会出错，因为 vᵢ=0 时 (7) 对应的因子为 1。下面通过补指定位数化解，允许各段相邻。

设 (5) 成立，记 l₀=s+1，取

```math
\xi=\frac{\min(\varepsilon,0.001)}{10(s_0+1)},\qquad
 g=\lceil\log_2 m+3\xi n\rceil .
```

P₀ 个二进位中最初未规定的总位数 F=P₀-w 满足

```math
F\ge\log_2\beta+l_0\log_2m+\varepsilon n-O(1).
```

把所有长度小于 g 的内部空段逐一填满，枚举其全部取值，将两侧的已定段合并。如果最高未定空段也短于 g，就同样填满，并将顶端已定部分作为区间前缀，即缩短 P₀，平移 C。最低位起的未定段不需要这一步。每去掉一个这样的空段，格的维数降低 1，未定位数损失小于 g。对零长度空段也如此处理。

设此时维数为 l。再将剩余自由位数精确调整到

```math
F_*=\left\lceil\log_2\beta+
                                l(\log_2m+2\xi n)\right\rceil .      \tag{13}
```

这一步只需补指定若干位，不增加段数。

- 还剩至少 F-(l₀-l)g 位。减去 F∗ 后至少为 εn − 3l₀ξn − O(1) > 0（隐常数只依赖 s₀）。

- 保留每个内部或最高空段至少 g 位只需 (l-1)g 位。由 log₂ β=(log₂ (9/8)-η)n+O(1)>0.16n，有 F∗>(l-1)g。

- 因此可以从每个空段紧邻已定段的一端逐位填入，最低空段允许减到零。若没有已定段，直接将多余的高位作为前缀。所有填入的位都枚举其全部取值，得到不交划分。划分的形状不依赖填入的值。

每个细分问题都有 H₀=F∗-log₂ β，其余各空段满足

```math
\log_2G_i\ge g\ge(H_0+\xi n)/l
```

对充分大的 n 成立。若 l=1，格就是一条等差数列，(10) 由最短长度等于行列式直接得到，此时 (8) 中只有含小数部分的最低段。由 (12) 得 Eₗ = O(2^(−ξn))。各细分问题的主项是 2^(F∗)/(mβ)，细分总数为 2^(F−F∗)。相加保留相同的统一相对误差。故计数为

```math
\frac{2^{P_0-w}}{m\beta}\left(1+O_{s_0}(2^{-\xi n})\right). \tag{14}
```

取 P₀=R，C=0 即证明定理 1 与附加同余版本。这里以及下文的“充分大”依赖 ε,s₀，没有从 (7) 获得可实用的起点。

## 5　位数足够时的分离

证明定理 2。设两个不同的 a,a' 都在 0<a,a'<Q 内，模 D 同余，记录均小于 2^(R+2)，所选各位相同。按 (8) 对两个记录分别分解，取 P₀=R+2、C=0。令 d=(a-a')/D，vᵢ 为相应未定位字段的差。由 (2)，

```math
0<|d|<Q,\qquad
 \left|\beta d-\sum_i2^{q_i}v_i\right|<2^{p_1}+2\le3\cdot2^{p_1},
 \qquad \max(1,|v_i|)\le G_i .
```

所以 (7) 左端至多

```math
3\frac{2^{R+2-w}}{\beta}
              =2^{\eta n-w+O(1)}\le2^{-\varepsilon n+O(1)} .
```

用 ξ=ε/2 得矛盾。特别地，取一个数为 A，另一个为任一短候选，就得到 (6)。证明不需要把真实 A 先假定成短候选。

**高位条件的代价。** 同一证明允许用 P₀ 代替 R+2，其中 R+2 ≤ P₀ ≤ n，只需

```math
w\ge P_0-\log_2\beta+\varepsilon n.               \tag{15}
```

每额外放宽一位高位上界，这个充分条件就多要一位。若完全不预先限制 Bₜᵣᵤₑ，可用 Bₜᵣᵤₑ<2Y，取 P₀=⌈log₂ (2Y)⌉，得到充分读位数 (log₂ (4/3)+η+ε)n+O(1)。这个无高位条件的版本只给充分界。

**简单的有效特例。** 若只取一段 [p,q)，在完整区间 [0,2ᴿ) 中固定该段的任一模式，线性变量 y 对应 2^(R−q) 个长度为 2ᵖ 的区间。在 k ≡ k₀ mod m 下，线性点间距为 mβ。由 (2) 逐个区间向内、向外各留 ω，实际数量与 2^(R−q+p)/(mβ) 的绝对差至多

```math
2^{R-q}\left(1+\frac{2\omega}{m\beta}\right) .
```

此处取 ω<1/2。当 2ᵖ 远大于步长时已经很有用，低位段则需要前面的统一论证。

## 6　与 F121 两个素数窗口同时使用

**推论 4。** 在定理 1 的条件下，若 qₛ ≤ R−2，则任何指定模式都可由指数多个短候选实现，同时可以要求 x/2 < a < x，并且下列两组移位在各自窗口内都没有素因子。这里 X = QY−a，两个窗口取自前稿《华林取整问题中相邻行的乘积、逆元扭曲和单点识别》第 5、6 节。

```math
\begin{aligned}
 \mathcal P_1&=\{p\ \mathrm{prime}:0.326n<p\le0.648n\},\\
 \mathcal P_2&=\{p\ \mathrm{prime}:0.218n<p\le0.315n\},\\
 p&\nmid(a+H/9^i)(a+X/9^i)\quad (p\in\mathcal P_i,\ i=1,2).
\end{aligned}
```

**证明。** 取 P₀ = R−2，令 Z = 2^(R−2)，C = Z⌈W/(2Z)⌉。因 W ≥ 4Z，区间 [C,C+Z) 包含于 [W/2,W]。使用第 4 节的内盒，必有 W/2 < y(a) < W，即 x/2 < a < x。由 (14)，指定模式在此内盒中的候选数为

```math
N_*=\frac{Z}{\beta\,2^w}(1+O(2^{-\delta n})).
```

对每个窗口素数，禁用条件至多排除 k 的两个剩余类。事实上两种整除分别等价于

```math
9^i a+H\equiv0\pmod p,\qquad (9^i-1)a+QY\equiv0\pmod p.
```

当 n 充分大时，p 与 9ⁱ、9ⁱ−1 及 D 互素。用 (14) 的 m = p 情形，每个禁用类在内盒占至多 (1+o(1))/p。因 p ≤ n、段数有界，使用 ε/2 代替 ε 即可统一满足 (5)。

两窗口中的素数倒数和为 O(1/ln n)。一条直接证明是将素数按区间 (u,2u] 分组，从 u = ⌊0.218n⌋ 起逐次翻倍，至多两组已覆盖所有窗口素数。每组素数的积整除二项式系数 C(2u,u) ≤ 4ᵘ，故每组至多有 u ln 4/ln u 个。将这些比例直接相加，删去总比例至多 O(1/ln n)，不需要素数事件相互独立。若要求 X ≠ H，再删去至多一个候选即可。

**能推断什么。** 即使事先知道真实平方记录中这些位置上的值，仍能构造匹配者，使 F121 两个窗口的移位乘积都没有贡献。此结论针对替代分子，不能据此推断真实误差 A 的移位也避开了这些素数。若另加一个模 m 的 k 剩余类，条件 (5) 还允许在余量充足时指定若干素数的精确同余信息。

## 7　与相邻取整记录的兼容性

以上构造可保留前稿的三倍递推。对 |v| ≤ T，令 Xₙ₊ᵥ = 3ᵛ X。因 3ᴷ 整除 X，且 K+v ≥ Lₙ₊ᵥ，所有这些数都是奇整数，相应的三进深度成立。由 X ≡ H (mod 2ʰ) 及 3 可逆，各位置还保留真实幂的低 h 个二进位。

若 Y−x < 3⁻ᵀ，则局部取整值也全部保留。因为 Y−x 和 a/Q 都在 (0,3⁻ᵀ)，从 (3/2)ᵛY 各减去相应偏差时，v ≥ 0 的减量都小于 2⁻ᵛ，v = −j < 0 的减量都小于 3⁻ʲ。起点的分母分别整除 2ᵛ 或 3ʲ，上取整相同。于是

```math
\left\lceil X_{n+v}/2^{n+v}\right\rceil=Y_{n+v}\qquad (|v|\le T).
```

这个相容性是条件推论。位段计数与窗口规避本身无需假定 Y−x 很小。若只处理充分大的 n，更弱的指数近整数条件本身也可能只发生有限次，因此不能把条件推论当作无穷多个真实样本。

## 8　剩余问题与复算

**距离完整证明还差什么。** 上述计数只说明一批给定位置的二进位无法辨别真实分子。超过临界位数后，问题变成真实读位结果是否位于候选的像中。单射只能把可能的匹配数降到 0 或 1。要排除 1，仍需利用固定的 n 和 2n 同时决定 Yₙ 与 Y₂ₙ 这一事实。本稿未改进全指标距离底数。

下面两段代码用 JavaScript 大整数做有限验证。第一段覆盖 11 个指标，逐项核对 20,333 个候选的精确线性化、101,665 次读位、42,774 对同模式相邻样本的差值界、726 个有效单段计数界、6,015 次窗口禁用类等价式。第二段对低位至高位排列的短位掩码测试 24,522 组形状与间距，核对 75,482 种未定位数调整。它们检验代数与边界，不给子空间定理提供显式起点。

## 附录 A　平方记录、读位与窗口同余

```javascript
// ES2020. All powers, floors, endpoints and counts use exact integers.
function verifySquareRecords() {
  const test = b => { if (!b) throw Error("check failed"); };
  const two = i => 1n << BigInt(i);
  const three = i => 3n ** BigInt(i);
  const mod = (x, m) => (x % m + m) % m;
  const bits = x => x.toString(2).length;
  const ceil = (a, b) => (a + b - 1n) / b;
  const cases = [], nset = [80,400,800,1200,1800,2400,3100,3600,4100,4600,5000];
  let records = 0, pairs = 0, slabs = 0, readings = 0, sieved = 0;
  for (const n of nset) {
    const Q = two(n), H = three(n), Y = ceil(H,Q), A = Q*Y-H;
    const T = Math.ceil(n/10), h = Math.floor(n/20);
    let L = 0, t = three(n-T);
    while (t < two(2*(n-T))) { t *= 3n; ++L; }
    const K = T+L, D = two(h)*three(K);
    const R = bits(2n*H*H/(Q**3n))-1;
    const b = a => Y*Y-ceil((Q*Y-a)**2n,Q*Q);
    const score = a => (2n*H*a+a*(2n*A-a))/(Q*Q);
    test(b(A) === score(A));
    const a0 = A%D, data = [];
    for (let a = a0; a*Q < H; a += D) {
      const z = b(a);
      test(z === score(a) && z < two(R+2));
      test((Q*Y-a)%three(K) === 0n && (a+H)%two(h) === 0n);
      test((a*(2n*A-a))**2n < (2n*H)**2n);
      data.push([a,z]);
      ++records;
    }
    test(data.some(([a]) => a === A) === (A*Q < H));
    // One to three disjoint intervals. Include very short and zero gaps.
    const masks = [[[0,2]],[[R-4,R]],[[0,2],[2,4]],
                   [[1,3],[4,6],[R-3,R]],[[0,1],[5,7],[R-4,R-2]]];
    for (const windows of masks) {
      const extract = (z,i,j) => (z>>BigInt(i))%(two(j-i));
      let last = null;
      for (const [a,z] of data) {
        const p = windows[0][0], top = R+2;
        let U=0n, v=0n, product=two(p), w=0;
        for (let i=0; i<windows.length; ++i) {
          const [l,r]=windows[i], next = windows[i+1]?.[0] ?? top;
          U += two(l)*extract(z,l,r);
          v += two(r)*extract(z,r,next);
          product *= two(next-r);
          w += r-l;
        }
        test(U+v+z%two(p) === z && product === two(top-w));
        if (last && last[0] === U) {
          const diff = 2n*H*(a-last[1])-(v-last[2])*Q*Q;
          test(diff**2n < ((two(p)+2n)*Q*Q)**2n);
          ++pairs;
        }
        last = [U,a,v];
        ++readings;
      }
    }
    // Effective one-block bound, including restricted arithmetic classes.
    for (const size of [1,2,4]) for (const m of [1n,3n,7n]) {
      const p=R-size, counts=Array(2**size).fill(0n);
      for (let k=0;k<data.length;k++) {
        if (BigInt(k)%m === m-1n && data[k][1] < two(R)) {
          ++counts[Number(data[k][1]/two(p))];
        }
      }
      for (const num of counts) {
        const den=2n*H*D*m;
        const diff=num*den-two(p)*Q*Q;
        test(diff**2n <= (den+4n*H)**2n);
        ++slabs;
      }
    }
    // Forbidden residues for both prime windows, using integer endpoints.
    for (let p=5;p*1000<=648*n;++p) {
      const i = p*1000>326*n ? 1 : (p*1000>218*n && p*1000<=315*n ? 2 : 0);
      if (!i) continue;
      let prime=true;
      for (let j=2;j*j<=p;++j) if (p%j===0) { prime=false; break; }
      if (!prime) continue;
      const P=BigInt(p), r=three(2*i);
      for (const [a] of data.slice(0,4)) {
        const X=Q*Y-a;
        test(mod(a+H/r,P)===0n ? (r*a+H)%P===0n : (r*a+H)%P!==0n);
        test(((a+X/r)%P===0n) === (((r-1n)*a+Q*Y)%P===0n));
        ++sieved;
      }
    }
    cases.push([n,data.length]);
  }
  return {cases,records,readings,pairs,slabs,sieved};
}
verifySquareRecords();
```

## 附录 B　短间隙与自由位数调整

```javascript
// Check the gap-refinement step on every short binary mask.
function verifyRefinement() {
  let shapes=0, partitions=0;
  for (let P=3;P<=12;P++) for (let mask=1;mask<2**P;mask++) {
    // Use low-to-high strings. A "1" is already fixed.
    const s=mask.toString(2).padStart(P,"0").split("").reverse().join("");
    for (let g=1;g<=3;g++) {
      let base=s.replace(/0+/g,(z,i)=>i>0 && z.length<g ? "1".repeat(z.length) : z);
      const free=(base.match(/0/g)||[]).length;
      const runs=[...base.matchAll(/0+/g)];
      const cost=runs.filter(m=>m.index>0).length*g;
      if (cost>free) throw Error("gap");
      ++shapes;
      for(let goal=cost;goal<=free;++goal) {
        let drop=free-goal;
        let refined=base.replace(/0+/g,(z,i)=>{
          const take=Math.min(drop,z.length-(i===0 ? 0:g));
          drop-=take;
          const filled="1".repeat(take), left="0".repeat(z.length-take);
          return i===0 ? left+filled : filled+left;
        });
        if (drop!==0 || (refined.match(/0/g)||[]).length!==goal)
          throw Error("total");
        for (const z of refined.matchAll(/0+/g))
          if (z.index>0 && z[0].length<g) throw Error("short");
        ++partitions;
      }
    }
  }
  return {shapes,partitions};
}
verifyRefinement();
```
