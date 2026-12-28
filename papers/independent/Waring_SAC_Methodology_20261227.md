# 合成算术上同调（SAC）的方法论及其对华林取整问题的适用性

**研究交接稿 · 2026-12-27**

## 摘要

本文梳理 OpenAI 于 2026 年 12 月 25 日发布的强 Birch–Swinnerton-Dyer（BSD）猜想研究系列（family 387）中提出的 Synthetic Arithmetic Cohomology（SAC，合成算术上同调），重点讨论这一方法是否能够用于当前的华林取整问题。

**核心判断：SAC 值得作为一条独立于既有 ATG 参数优化的研究路线，但目前没有现成定理能直接证明华林取整猜想。** 其潜在价值在于，以截面、局部限制、上同调障碍、联合解码及行列式缺陷统一实数和有限位点的数据。真正的困难是建立能够保留孤立反例的有限尺度、带标记的定量比较，而不能仅凭渐近长度为零就宣布不存在反例。

本文依据 SAC 四卷原始 PDF 的引言、主要定理以及相关技术章节，并对照强 BSD 和 Artin 插值配套稿。四卷共 1943 页；本稿属于方法论研究与跨问题应用设计，并不是对整个 SAC 系列的逐页独立证明审计。以下以“论文中的定理”与“针对华林问题的拟议迁移”分别表述。

---

## 1. 当前目标与研究背景

目标猜想为对每个整数 $n\ge 2$，

$$
\left\lfloor\frac{3^n-1}{2^n-1}\right\rfloor
=\left\lfloor\left(\frac32\right)^n\right\rfloor.
$$

令

$$
H=3^n,\quad Q=2^n,\quad x=H/Q,\quad Y=\lceil x\rceil,\quad
A=QY-H,\quad t=A/H .
$$

则潜在反例等价于

$$
0<A<x,\qquad A\equiv-H\pmod Q,
$$

也即

$$
0<t<2^{-n},\qquad t+1=\frac{2^n Y}{3^n}.
$$

原问题可写成一侧距离下界：

$$
\delta_n=\lceil(3/2)^n\rceil-(3/2)^n\ \ge\ (3/4)^n.
$$

对于最小反例，约去公共的 3 因子可推出更小指标的反例，故可取 $3\nmid A,Y$。又由同余知 $A$ 为奇数。

当前研究已经涵盖 ATG、Padé、有效丢番图逼近、Witt 进位、移位素数、分歧分类、纯 3 幂分母、三进逆元及跨层短同余等路线。关键瓶颈是：对可能反例的必要结构已获得较强限制，但还没有一致排除一个孤立反例的全局定理。有限扫描或继续缩减反例段数并不能自动解决这一问题。

## 2. SAC 与 ATG 的关系

SAC 并非全然独立于算术张量几何（Arithmetic Tensor Geometry, ATG）。SAC II §1.5 及 SAC IV 引言明确将其视为 ATG 与 BSD 秩问题相关构造的延伸。二者的侧重点不同：

| 维度 | ATG | SAC |
|---|---|---|
| 基本对象 | 张量、滤过、阿代尔比较、价格或高度 | 截面对象、限制映射、上同调复形、带系数的实现 |
| 主要问题 | 同时满足不同位点的约束需付出多少代价 | 哪些局部数据不能由统一的全局截面实现 |
| 关键不变量 | 张量范数、秩、成本、比较量 | Euler 特征、实值长度、谱能量、映射锥与对数行列式 |
| 潜在用途 | 辅助多项式、逼近、定量高度不等式 | 局部—全局障碍、联合读取、相对体积与谱比较 |

SAC 的新意不是丢弃原有张量机制，而是在同一个兼容的截面系统之上引入上同调，使得局部条件不相容所产生的障碍本身成为可研究的对象。

## 3. 四卷 SAC 的主要构造

### 3.1 SAC I：Construction and Riemann–Roch

**主要出处：** Definitions 2.1–2.7，Theorems 2.8–2.9，51.2，53.1。

将经典曲线乘积上的除子复形

$$
R\Gamma(C^I,\mathcal O_{C^I}(D))
$$

作为原型，为设想中的算术乘积

$$
\overline{\operatorname{Spec}\mathbf Z}
\times_{\mathbf F_1}\cdots\times_{\mathbf F_1}
\overline{\operatorname{Spec}\mathbf Z}
$$

直接构造坐标图、限制映射和截面系统，不要求先构造其底层概形。

每个轴有极点界（pole bound），轴之间则通过相对时间和 Galois 标记规定对角线平移上的消失条件（seam）。截面对象

$$
\Gamma_{\rm arith}(D)=H^0(R\Gamma_{\rm arith}(D))
$$

记录允许的数据，高阶上同调反映局部限制不相容或扩张受阻所产生的障碍。

长度 $\ell$ 取非负实值，具有短正合列可加性以及张量乘法性。在一个轴上的基本公式为

$$
\ell\Gamma_{\rm arith}(B)=\max(w(B),0).
$$

例如整数绝对值上界为 $e^{NA}$，同时要求被 $\ell_0^{\lceil Ns/\log \ell_0\rceil}$ 整除，那么允许整数数目的归一化对数在 $N\to\infty$ 时趋于 $\max(A-s,0)$。这里的归一化极限非常重要：它并不是原始有限集合的点数。

若两个轴之间的 seam 为 $p(t,g)$，定义其谱能量（SAC I (2.1)）

$$
E(p)=\frac12\sum_{\pi\in\widehat G}\sum_{\gamma\in Z_\pi}
\left\|\int_{\mathbb R\times G}
 e^{(1/2+i\gamma)t}p(t,g)\pi(g)^{-1}\,dt\,dg
\right\|_{\mathrm{HS}}^2.
$$

这里 $Z_\pi$ 是相关 Artin L 函数零点的虚部多重集，$dg$ 为归一化计数测度。理论使用配套 Artin 论文的零点位置与正插值结果作为输入，不应反过来将此处公式当作独立证明 Artin RH。

在两轴情形，算术 Riemann–Roch 公式给出

$$
\chi(D)=w_1w_2-E(p).
$$

当 $w_1w_2\le0$ 时，只有 $H^1$ 可以非零，其长度为 $E(p)-w_1w_2$。若多轴之间的非零谱能量边构成森林，令矩阵 $M_D$ 的对角元为 $w_i$，非对角元为 $\sqrt{E(p_{ij})}$，则

$$
\chi(D)=\det M_D.
$$

**边界：** 一般含环图虽然也有复形，但该森林行列式公式不能无条件推广到含环图。论文指出甚至三角形的额外修正项尚未确定。若未来把三种读数组织成含环图，必须另行处理该问题；不能简单地把三个素数位点等同于三个轴。

正插值（Artin companion, Theorem 1.3，Corollary 6.5）使任意 seam 可以由适当非负修正补成 null seam，即其 Artin 零点谱能量为零。选择分离的修正支集，再取扩大截面空间的交集，可以恢复原来的截面条件。

**对华林问题最重要的部分：** SAC I Theorems 51.2、53.1 允许在一套共同截面系统中同时实现多种代数点 jet 滤过、地方约束和联合限制长度，并证明适用于非线性信息恢复协议的熵不等式。这提供了研究多种算术条件联合读取的路径。不过证明采用归一化长度、ultrafilter 等极限框架，其结论本身并不保证对任意指定有限指标的单点检测。

### 3.2 SAC II：Comparison to Galois cohomology

**主要出处：** Theorem 1.5，Corollary 1.6，Theorem 1.7，Theorem 7.13，§52。

设 $G_{K,S}$ 为在有限集合 $S$ 之外不分歧的 Galois 群，$M$ 为有限 Galois 模。通过有限系数标签、限制映射及局部 Laurent 展开，SAC 实现相应的 Galois 局部化图。

经典紧支集 Galois 上同调的模型为

$$
C_c(K,S;M)=\operatorname{fib}\left[
C^\bullet(G_{K,S},M)\longrightarrow
\bigoplus_{v\mid S} C^\bullet(G_{K_v},M)
\right].
$$

论文的比较定理在辅助有限系数等条件下，可用两个活跃轴恢复局部化图至导出同构；固定系数、固定轴数时则有明确的比较次数限制。Selmer 局部条件通过局部系数扩张被表示为核条件，使相应 Galois 类在扩张后成为上边界。

另一个重要结果是带缺陷的乘积公式。对于满足 Theorem 7.13 条件的复形映射 $F$，有

$$
\sum_v d_v(F)=
\sum_j(-1)^j\ell H^j(\operatorname{Cone} F),
$$

其中 $d_v(F)$ 为局部对数行列式或体积变化，右侧为映射锥的交替计数长度。局部实现均为同构并不自动保证抽象算术范畴中的全局同构，映射锥可能仍携带非零缺陷。

**可能的迁移启示：** 我们可以尝试把 real/2-adic/3-adic 的共同限制组织成限制图及其带标记缺陷。但原论文的 Selmer 比较有具体的 Galois 模与 Kummer 局部条件，不能把一般的短区间同余直接宣称是 Selmer 条件。

### 3.3 SAC III：Periods, heights and regulators

**主要出处：** Theorem 1.1，Corollary 12.3，Theorem 92.2。

在 BSD 中，设

$$
B(A/K)=
\frac{\Omega_K(A)R_K(A)\#\Sha(A/K)}
{\#A(K)_{\rm tors}\#A^\vee(K)_{\rm tors}}
\prod_{v\nmid\infty} c_v(A).
$$

SAC III 用穿过阿贝尔簇及其环面扩张的环路和通向有理点的路径构造共同基底；实位记录周期和高度配对，有限位点则记录严格 Selmer 复形的格指数。对于几何同源且 Mordell–Weil 总秩相同的两组对象，在共同实现中比较对数行列式，得到相对中心体积，进而与上述 BSD 算术量的比值联系起来。

Corollary 12.3 的“table reading”也是值得关注的技术：同时读取代数点的 jet，控制读取映射的余核长度及局部投影的极点代价。该结果的误差是在特定归一化长度框架内度量，不能直接当作每一个实际整数点的误差界。

### 3.4 SAC IV：L-functions of abelian varieties

**主要出处：** Theorems 1.2–1.4，26.3。

在算术截面复形中，让局部 Frobenius 随时间位移 $\log p$ 作用并附上权重 $e^{-z\log p}$，则形如 $1-p^{-z}F_p$ 的局部微分对应 Euler 因子。对相关对数行列式取交替和，经过省略和恢复局部 Euler 因子，得到与 $\log|L(A,1+z)|$ 对应的势函数。

SAC III 的相对体积比较最初仍有按几何同源类划分的未知常数。SAC IV Theorem 26.3 在相同的算术系统中下降各位点的 Lie 坐标，证明绝对比较所需的全局同构，利用乘积公式消除未知常数。Theorems 1.2–1.3 给出中心首项绝对值和阶数的结论。另有一般 BSD 配套论文通过 Euler 对数和 Frobenius 迹的光滑和式估计处理首项符号。

归纳而言，SAC 的方法论可表示为：

$$
\boxed{
\text{共同截面系统}
\ \longrightarrow\ 
\text{限制及局部化复形}
\ \longrightarrow\
\text{上同调与行列式缺陷}
\ \longrightarrow\
\text{算术侧和解析侧的双重计算}
}
$$

强 BSD 的成功依赖于其两侧具有可被明确比较的共同对象，并且能消除比较中的常数与符号歧义。不能假定任意数论问题也会自动拥有这种双重计算。

---

## 4. 对华林问题的直接迁移障碍：孤立点可能消失

令 $X=(3/2)^n$、$M=2^n$、$r_n=(-3^n)\bmod M$（取 $0\le r_n<M$）。所需排除的是

$$
0<a<X,\quad a\equiv r_n\pmod M.
$$

将其齐次化为带标记的二维格

$$
\Lambda_r=\{(a,b)\in\mathbf Z^2:a-rb\equiv0\pmod M\},
$$

取切片 $b=1$。格的基可取 $(M,0),(r,1)$，故

$$
\operatorname{covol}(\Lambda_r)=M,
\qquad
\log(X/M)=n\log(3/4)<0.
$$

然而，对于 $n\ge3$：

- $r=1$ 时切片内确有 $a=1$ 满足短区间条件；
- $r=M-1$ 时切片内没有满足条件的正整数。

两个格的指数、行列式及区间宽度完全相同，但所求答案不同。

**因此，仅计算格体积、负宽度、总长度、或对所有 residue 平均的分布，都不足以证明此猜想。** 必须保留特定 residue $r_n$、切片 $b=1$、正误差一侧条件和精确有限尺度。SAC 的归一化长度为零，并不直接等价于原有限规模的整数集合为空。将零长度当作无解，将造成逻辑漏洞。

这个例子只是对迁移方法的严格诊断，不是对所有 SAC 工具的否定。SAC 的联合限制、带系数标签及附加标记可能保留更丰富的信息，需要进一步构造和定量化。

## 5. 三条可执行的 SAC 研究路线

### 路线 A：联合截面与精确解码（优先）

将同一个 $(A,Y,n)$ 的实位大小、二进整除，以及三进逆元和跨深度短乘积证书组织成共同的数据读取系统。重点阅读 SAC I §14、§31–35、§51–53 和 SAC III §12。

近期相关项目稿：

- 《Waring_Window_Cost_20261227.md》：对两个素数窗口的局部记录做到精确计数；放宽真实条件 $X=3^n$ 后可以出现大量对照点。
- 《Waring_Ternary_Inverse_20261227.md》：在指定三进深度内，短乘积同余可以排除反例，且对上取整值的模逆元亦有结构约束。
- 《Waring_Depth_Transfer_20261227.md》：短乘积同余的跨深度结构，以及潜在反例对后移指标的分离限制。

这些结果尚需按原稿假设使用。关键不在再次获得必要条件，而在证明某个能够排除反例的短证书必然存在，或证明真实点无法来自相容的全局截面。

**具体任务：** 将 $\Lambda_{r_n}\cap\{b=1,\ 0<a<X\}$ 编码为带标记的有限尺度读取问题；比较真实 $3^n$ 数据与复制局部窗口记录的放宽数据。先建立明确的有限比较误差，检验联合条件能否保留单点，再考虑使用归一化极限框架。不能通过扩大扫描范围替代该任务。

### 路线 B：有限系数上同调与障碍行列式

借鉴 SAC II 的有限系数标签、紧支集局部化以及映射锥缺陷公式，探索由

$$
A+3^n=2^nY
$$

定义的局部限制图。分析模 $2^n$ 的平移类在实数窄区间以及模 $3^k$ 附加读取条件下的相容性。

此处应当显式给出：

1. 局部数据所属对象、系数范畴与各箭头；
2. 特定仿射平移、正区间与指定指数如何保存在标记中；
3. 需要计算的核、余核或映射锥；
4. 计算该缺陷的两条真正独立的路线，例如局部算术计算和全局体积或谱比较；
5. 为什么得到的矛盾能够排除单个候选，而不是只限制反例的密度。

若把区间仅替换为它生成的加法群，或仅计算所有平移均共有的格指数，就已经丢失了真正的难点；这样的构造应判为不充分。

### 路线 C：Artin 谱能量与有理数幂的解析表达

以下是一个针对本题的精确解析恒等式。设 $G_n=(\mathbf Z/2^n\mathbf Z)^\times$；令

$$
S_n(\chi)=\sum_{\substack{1\le a<X\\a\ \mathrm{odd}}}\chi(a),
\qquad X=(3/2)^n.
$$

由有限群特征正交性，潜在反例计数恰为

$$
\boxed{
N_n=\frac1{\varphi(2^n)}
\sum_{\chi\bmod 2^n}
\overline{\chi(-1)\chi(3)^n}\ S_n(\chi).
}
$$

因为 $X<2^n$，有 $N_n\in\{0,1\}$。主特征贡献

$$
P_n=\frac{\#\{1\le a<X:a\text{ 为奇数}\}}{2^{n-1}}
=(3/4)^n+O(2^{-n}).
$$

设非主特征的归一化和为 $E_n=N_n-P_n$。一个充分排除条件是

$$
|E_n|<1-P_n.
$$

可以尝试在 cyclotomic 层 $K_n=\mathbf Q(\zeta_{2^n})$ 中，用 SAC I 的 Artin 谱能量、正插值或联合读取不等式研究带权特征和。配套一般 BSD 论文的两种不同能量读数产生矛盾的方式，也值得参考。

**严格边界：** 上式特征正交恒等式是精确的初等重述，不是已获得的新距离下界。要利用 SAC，必须额外建立对随 $n$ 增长的导子 $2^n$ 一致有效的定量估计，并保留高度相关的权重 $\chi(3)^n$。固定 Galois 层的谱公式、RH、通常的平均分布结论，或对各特征分别取绝对值的粗估计，都不能直接给出所需的单点界。

## 6. 建议的研究次序与可证伪标准

**第一阶段：有限尺度原型。** 在普通整数格、模 $2^n$ 与模 $3^k$ 的有限系数模型中，设计一个保留指定平移和切片的限制图，找出原型能否区分第 4 节的两个格例子。如果不能，应修改所记录的不变量，不必先重建整个 SAC。

**第二阶段：查原论证中的实际损失。** 优先核对 SAC I §§51–53 的长度归一化与秩损失；SAC III Corollary 12.3 的 jet 读取误差；SAC II Theorem 7.13 的模型与实现假设；SAC IV §§26–29 的共同地方坐标下降。确定是否存在针对本题可证明的有限尺度版本，区分“有共同实现”与“可计算且有明确常数”。

**第三阶段：将已知短证书嵌入联合模型。** 尝试证明三进短同余证书、后移分离或其他必要条件之间存在强制不相容，并直接利用 $3^n$ 及 $2^n$ 的真实关系。已有的共同参数障碍说明单个反例未必能机械复制出许多独立点，因此不能依赖无保证的放大步骤。

**第四阶段：解析谱比较作为备选。** 研究上述精确特征和的联合消去，若只得到密度、平均或不够强的绝对误差，则不能宣称解决问题。若能获得针对 $N_n$ 的一致严格上界 $<1$，则将直接完成目标范围内的排除。

可接受的真正进展包括：

- 一个能区分真实指数点及局部对照点的新不变量；
- 一个可证明的有限尺度联合限制定理；
- 一个强制产生短排除证书的定理；
- 或一个明确的结构性障碍，证明某类 SAC 构造必然丢失单点信息。

仅更换术语、增大有限扫描范围、缩减反例段数、证明固定 Galois 层上的一般性质、或得到未知常数巨大且不能覆盖待证区间的形式结果，都不能被当成完整证明的进展。

## 7. 参考原文与核对位置

以下 PDF 均来自 OpenAI 官方数学仓库 2026-12-25 的 family 387。本文使用固定提交 `0364b3e06d1c3b91010358658966a9ae79491f15` 的原文。仓库中的声明为新发布的研究成果，强 BSD 及整个新理论的证明仍需独立数学审阅；本稿不声称已完成该审阅。

1. [官方发布记录：December 25, 2026](https://github.com/openai/math/blob/main/history.md#december-25-2026)
2. [Synthetic arithmetic cohomology I. Construction and Riemann–Roch](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/paper.pdf)；Definitions 2.1–2.7，Theorems 2.8–2.9，51.2（p.391），53.1（p.413）。
3. [Synthetic arithmetic cohomology II. Comparison to Galois cohomology](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/paper.pdf)；Theorem 1.5，Corollary 1.6，Theorems 1.7、7.13，§52。
4. [Synthetic arithmetic cohomology III. Periods, heights and regulators](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-III-Periods-heights-and-regulators-December-25-2026/paper.pdf)；Theorem 1.1，Corollary 12.3（p.91），Theorem 92.2。
5. [Synthetic arithmetic cohomology IV. L-functions of abelian varieties](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-IV-L-functions-of-abelian-varieties-December-25-2026/paper.pdf)；Theorems 1.2–1.4，26.3（p.164），§§26–29。
6. [Artin holomorphy and positive interpolation](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/paper.pdf)；Theorems 1.1、1.3，Corollary 6.5。
7. [The strong Birch and Swinnerton-Dyer conjecture for elliptic curves over Q](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-strong-Birch-and-Swinnerton-Dyer-conjecture-for-elliptic-curves-over-Q-December-25-2026/paper.pdf)；Theorems 1.1、1.4。
8. [The Birch and Swinnerton-Dyer conjecture for abelian varieties over number fields](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/paper.pdf)；Theorem 1.1 及引言中关于两种能量读数的介绍。

---

**交接结论：** 请将 SAC 优先用于寻找能够保留一侧正误差、特定指数及仿射切片的全局相容性障碍。先验证有限尺度模型，再决定是否需要完整理论。不要把形式上的算术 Riemann–Roch、归一化长度消失或局部行列式恒等式当成原猜想已经被证明。
