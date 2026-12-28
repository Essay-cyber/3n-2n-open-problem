# 华林取整问题中的分块商、投影秩与低位条件

研究续稿　2026 年 12 月 28 日　待独立审阅

## 主要结果

上篇 [1] 将华林取整问题化为在 $C_F$ 上寻找平均斜率低于 $-9^n$ 的非零丛商。本篇研究怎样选商。以下斜率和次数结论沿用 [1] 与 SAC I [2] 的假设，没有独立验证 [2] 的基础定理。

- **逐层控制。** 若真实余数落在短区间，$C_F$ 的所有丛商的负平均斜率至多为 $n3^n\log 2/\log 3$。上篇该处的界还带有短区间长度因子。
- **任意混合与逐标签加权的比较。** 对预先固定泛纤维核的任意商，可以选择同秩的逐标签加权商，在每个起点上同时做到负平均斜率至多损失 $6n3^n$。还得到一个最坏情形下的最优值估计，见定理 2 和推论 3。
- **一个具体候选。** 对 $n\ge7$，只用 $-3^n$ 的 $1+\lceil\log_2(2(1+\log n))\rceil$ 个低位就能选定一个等差数列。去掉其中的短区间后，由它定义的商在原等式成立时负平均斜率超过 $1.4\cdot9^n$，在原等式失败时至多为 $n3^n\log 2/\log 3$。选定标签不需要知道等式真假。**验证该商落在哪一侧仍是未解步骤。**
- **区间顺序的作用。** 当按低位切分时，不同剩余类之间的整格损失可以精确求出。只考虑一个剩余类内部的短区间，外部的全部修正由一个不含真实高位的取整和给出，见定理 6。

本篇没有排除新的孤立反例，也没有得到 $(3/2)^n$ 到整数距离的新下界。第 5 节另给出一个无穷等差数列，说明对所有区间外标签同时使用一个固定投影，有时连 $9^n$ 的阈值也无法保证。

## 1　记号和可变的起点

设 $n\ge7$。沿用 [1]，并写 $g$ 表示原来模 $Q$ 的群阶。

$$
 Q=2^n,\quad H=3^n,\quad X=H/Q,\quad G=(\mathbb Z/Q\mathbb Z)^\times,
 \quad g=Q/2,\quad F=\{z\in G:[z]_Q<X\},\quad V=G\setminus F.
$$

$[z]_Q$ 表示最小非负代表。真实余数为 $r=[-H]_Q$。由 $r=Q\lceil X\rceil-H$，

$$
 \left\lfloor\frac{H-1}{Q-1}\right\rfloor=\lfloor X\rfloor
 \quad\Longleftrightarrow\quad r\in V .
 \tag{1}
$$

令 $M=(H-2)(H+2)$，$D=QM$，$N=g\varphi(M)$。在 $E=\mathbb Q(\zeta_D)$ 上，群标签按模 $Q,H-2,H+2$ 的三个坐标书写。记

$$
 b=\log 3,\quad c=3/5,\quad \alpha=\log(5/2),\quad
 h(t)=e^{-t}\mathbf1_{(0,\alpha)}(t),\quad
 \rho=\frac{c}{bN},\quad K=\frac1\rho,\quad
 \lambda=\frac{nH\log 2}{b}.
$$

使用 [2] “Local intersection multiplicities” 的整个系统，包括无实位的有限 Galois 层、闭强扩张、相容的共尾细化和限制公理。带宽为 2，先验起初为零，剖面端点取较小单侧极限，无附加点条件。以单条带乘子为 1 归一化。$L$ 表示水平核，$T_0$ 表示中性丛 $T(2)$，$d$ 表示次数。对每个 $x\in G$ 定义

$$
 \begin{aligned}
 P_x(t,u)&=(N/c)h(t)\,\mathbf1_{\{u=(xH^{-1},-1,-1)\}},\\
 S_z(t,u)&=b^{-1}h(t-\log H)\,\mathbf1_{\{u=(z,-2,2)\}},\\
 S_U&=\sum_{z\in U}S_z,\qquad A_U=T_0/L(S_U).
 \end{aligned}
$$

这里 $H^{-1}$ 在模 $Q$ 下取，真实起点 $P_r$ 就是 [1] 的 $P$。改变 $x$ 只改变初始标签的第一个坐标，不意味着其他 $x$ 也是实际的幂余数。比较不同 $x$ 的目的，是区分构造本身和选中某一标签所需的信息。

给定 $0\le w_z\le1$，置 $S_w=\sum_z w_z S_z$，$A_w=T_0/L(S_w)$。质量为 $\mu(P_x)=1$ 及 $\mu(S_w)=\rho\sum w_z$，总质量小于 2。写

$$
 B_w(x)=L(P_x)/L(P_x+S_w),\qquad e(w)=d(A_w).
$$

以集合为下标时使用其示性函数。由 [1] 命题 1 的两个辅助模数隔离和 [2] 接触公式，

$$
 d(B_w(x))= e(w)-w_x,\qquad
 \operatorname{rk}B_w(x)=\rho\sum w_z .
 \tag{2}
$$

确实，在时间窗中只有 $m=3^n$ 能通过两个辅助坐标的检验。此时初始标签乘以 $H$ 后是 $(x,-2,2)$，局部接触对末端高度线性。无穷位、分歧位的排除理由与 [1] 相同。以下使用 [1] 引理 2 的单标签界

$$
 0\le e(\mathbf1_{\{z\}})\le 2nH/N .
 \tag{3}
$$

## 2　逐层加入标签，去掉短区间长度因子

对互不相交的 $U,W\subseteq G$，写

$$
 C_{U,W}(x)=L(P_x+S_U)/L(P_x+S_{U\cup W}),\qquad
 C_F(x)=C_{F,V}(x).
$$

负平均斜率记为 $\sigma(Y)=-d(Y)/\operatorname{rk}Y$，只对正秩丛使用。若 $Y$ 还含扭部分，以下次数下界仍成立，因为扭部分次数非负。

**引理 1。** 若 $x\notin W$，则 $C_{U,W}(x)$ 的每个非零丛商 $Y$ 满足 $\sigma(Y)\le\lambda$。若 $W=\{x\}$，则相应上界为 $\lambda+K+1$。

**证明。** 先令 $W=\{z\}$。交公式把 $C_{U,\{z\}}(x)$ 作为满秩子丛格嵌入 $A_z$，余核是 $P_x+S_U$ 与 $S_z$ 的接触。$A_z$ 为中性丛的商，斜率非负。

$S_U$ 和 $S_z$ 只在 2 上方、同一时刻有接触。正负时间差若非零，只可能对应 2 或其逆元，且被辅助坐标排除。奇素数惯性群固定第一个坐标。对同一轨道中的一对不同末端标签，设其相对作用在 $\zeta_Q$ 上给出的单位根比的阶为 $2^j$。[1] 引理 3 的下编号分歧群计算给出，交重数乘上该时刻任一侧权重至多为

$$
 \frac{H\log2}{b\varphi(2^j)} .
$$

对固定 $z$，另一侧每个阶至多有 $\varphi(2^j)$ 个标签，$1\le j\le n-1$。多标签侧求和，单标签侧取最大，合计至多为 $\lambda$。在 2 上方，$P_x$ 与 $S_z$ 不会同时出现在有接触的轨道中，这是 [1] 对偶数幂的辅助坐标检验。

若 $z=x$，还需在 3 上方下移 $K+1$。此处不分歧，每侧在有贡献的轨道上只有一个标签，交重数乘以两侧权重分别为 $K$ 和 1。若 $z\ne x$，不需要这项下移。由 [2] 的同时限制公式，下移后的 $A_z$ 包含于相应的满秩子丛格，所有商的平均斜率因此至少为 $-\lambda-(K+1)\mathbf1_{\{z=x\}}$。

最后将 $W$ 排列为 $z_1,\ldots,z_m$，依次加入一个标签。所得过滤的每一层是

$$
 C_{U\cup\{z_1,\ldots,z_{i-1}\},\{z_i\}}(x).
$$

在任意商中取这个过滤的像，每一层都是原相应层的商。若 $x\notin W$，将各层的 $d\ge-\lambda\operatorname{rk}$ 相加即可。这里相加的是次数与秩，统一的斜率界保持不变。证毕。

特别地，当 (1) 失败时，整个 $C_F(r)$ 的任一非零商都满足 $\sigma\le\lambda$。证明没有用 $|F|$ 的上界。

## 3　任意泛纤维投影与逐标签加权

### 3.1　每个标签能单独保留多少秩

把泛纤维写为下标 $\eta$。由水平核的交公式与秩相等，自然映射给出

$$
 C_F(x)_\eta \simeq (A_V)_\eta \simeq
 \mathcal D:=\bigoplus_{z\in V}(A_z)_\eta .
 \tag{4}
$$

这里没有断言整格直和分解。对每个 $x$，取一个丛商 $C_F(x)\twoheadrightarrow Y_x$，要求它们在 (4) 下有相同的泛纤维核 $N_0\subseteq\mathcal D$。可等价地在公共泛纤维上先指定一个有理核，在各格取其饱和代表。以下比较只需这些商存在且具有上述公共核。

写 $R=\operatorname{rk}Y_x>0$，令 $q$ 为泛纤维投影。对 $z\in V$ 记

$$
 a_z=R-\operatorname{rk}q\left(\bigoplus_{y\ne z}(A_y)_\eta\right)
     =\rho-\operatorname{rk}\operatorname{pr}_z N_0 .
 \tag{5}
$$

当 $z\in F$ 时约定 $a_z=0$。移去第 $z$ 个输入后，输出中损失的秩为 $a_z$。由于 $N_0$ 嵌入其各坐标投影的直和，

$$
 0\le a_z\le\rho,\qquad \sum_{z\in V} a_z\le R .
 \tag{6}
$$

**定理 2。** 对所有上述投影都有

$$
 \sigma(Y_x)\le \lambda+(K+1)\frac{a_x}{R}.
 \tag{7}
$$

而且可以只用 $N_0$ 的坐标秩选出一组 $0\le w_z\le1$，支撑在 $V$，使下列逐标签加权商与 $Y_x$ 同秩，

$$
 D_w(x)= L(P_x+S_F)/L(P_x+S_F+S_w),
$$

并对全部 $x\in G$ 同时满足

$$
 \boxed{\ \sigma(D_w(x))\ge\sigma(Y_x)-6nH.\ }
 \tag{8}
$$

这是单向比较。某个投影自身的次数可能很大，逐标签商的负平均斜率可以比它大很多。

**证明。** 若 $x\in F$，(7) 已由引理 1 给出。若 $x\in V$，用正合列

$$
 0\to C_{F\cup\{x\},V\setminus\{x\}}(x)
 \to C_F(x)\to C_{F,\{x\}}(x)\to0 .
$$

左端在 $Y_x$ 中的像秩为 $R-a_x$，其商秩为 $a_x$。分别使用引理 1 的两个界，得到
$d(Y_x)\ge-\lambda R-(K+1)a_x$。这也适用于个别投影，不需要先指定一族。

下面给出加权商的次数估计。若剖面 $S,S'$ 不交，则

$$
 d(T_0/L(S+S'))=d(T_0/L(S))+d(T_0/L(S'))-\ell(J_0(S,S')) .
$$

这是由交公式和加法映射得到的短正合列的次数关系。令 $\nu_z=\alpha H/(bN)$。由 [2] 的谱次数公式中能量的二次齐次性，对 $0\le t\le1$ 有

$$
 e(t\mathbf1_{\{z\}})=t^2 e(\mathbf1_{\{z\}})
             +2t(1-t)\nu_z\le (2nH/N)t .
$$

结合不交剖面的次可加性、(2) 与 $w|_F=0$，

$$
 \begin{aligned}
 d(D_w(x))&=e(\mathbf1_F+w)-e(\mathbf1_F)-w_x\\
 &\le \frac{2nH}{N}\sum_{z\in V}w_z-w_x.
 \end{aligned}
$$

因此，只要 $\sum w_z>0$，

$$
 \sigma(D_w(x))\ge K\frac{w_x}{\sum w_z}-\frac{2b}{c}nH
                 > K\frac{w_x}{\sum w_z}-4nH .
 \tag{9}
$$

按 (6) 先令 $w_z=a_z/\rho$，再按代表元递增顺序补足到 $\sum w_z=R/\rho$，每个分量最多为 1。这可行，因为 $R\le\rho|V|$。选出的权重与 $x$ 无关，且 $w_x/\sum w_z\ge a_x/R$。由 (7)、(9) 和 $\lambda+1<2nH$ 得 (8)。证毕。

**两个直接后果。**

1. 若删去任一标签后投影仍满秩，则全部 $a_z=0$。即使每个输入都参与该投影，也始终有 $\sigma\le\lambda$。例如两路同秩输入经各自同构后相加，删去任一路仍能覆盖输出，这种投影不能越过 $9^n$。
2. 对单个固定投影，可使 $\sigma(Y_x)>L>\lambda$ 的起点数至多为 $(K+1)/(L-\lambda)$，因为每个这样的起点都需占用超过 $(L-\lambda)R/(K+1)$ 的独有秩。

### 3.2　对一组候选标签同时有效的最佳界

**推论 3。** 设 $\varnothing\ne T\subseteq V$，$s=|T|$。在所有正秩、具有公共泛纤维核的商族中，令

$$
 \mathcal M(T)=\sup_{N_0}\ \min_{x\in T}\sigma(Y_x).
$$

则

$$
 \frac Ks-4nH\le\mathcal M(T)\le\frac{K+1}{s}+\lambda .
 \tag{10}
$$

下界由显式的整块商 $D_{\mathbf1_T}$ 达到或超过。上界由 (6) 选出某个 $x\in T$ 使 $a_x/R\le1/s$，再用 (7)。下界直接来自 (9)。整块商的泛纤维核正是 (4) 中不在 $T$ 的坐标直和，故属于同一比较范围。

若固定商秩 $0<R\le\rho|V|$，则 (10) 中的 $1/s$ 可以同时换成 $\min(1/s,\rho/R)$。上界再用 $a_x\le\rho$。下界在 $R/\rho\le s$ 时将权重均匀分给 $T$，否则在 $T$ 上全部取 1，把余量分到 $V\setminus T$ 即可。

这说明若要求同一个投影对一组可能起点都有效，混合标签能够取得的额外收益有统一上界。依赖 $x$ 的核不受 (10) 的统一上界约束，不能将此处的最坏情形断言套在单独的真实起点上。

## 4　只用少量低位选出一个商

### 4.1　一个初等的欧拉函数界

**引理 4。** 设 $n\ge7$，$M=9^n-4$，则

$$
 \frac M{\varphi(M)}\le \frac52(1+\log n).
 \tag{11}
$$

**证明。** 令 $\mathcal A$ 是素因子均整除 $M$ 的正整数集合，包含 1。记 $A=\sum_{d\in\mathcal A}1/d=M/\varphi(M)$。对 $d\in\mathcal A$ 赋予概率 $1/(Ad)$。按几何级数计算，

$$
 L=\mathbf E\log d=\sum_{p\mid M}\frac{\log p}{p-1}.
$$

因 $(M,6)=1$，小于等于 $n$ 的素数贡献至多为

$$
 \frac54\sum_{p\le n}\frac{\log p}p
 \le\frac5{4n}\left(\log(n!)+\sum_{p\le n}\log p\right)
 \le\frac52\log n.
$$

中间用 $\lfloor n/p\rfloor\ge n/p-1$ 和 $n!$ 的素因子分解。大于 $n$ 的素数贡献至多为 $(\log M)/n<2.2$。

用 $(u)_+=\max(u,0)$，取递减函数
$f(t)=t^{-1}(1-\log t/(2L))_+$，则

$$
 A/2\le\sum_{d\in\mathcal A}f(d)
       \le\sum_{(d,6)=1}f(d)\le 1+L/3 .
$$

第一步因为截去负部只增大平均。末步由不超过 $t$ 的与 6 互素的整数至多有 $t/3+2/3$ 个、分部求和及 $\int_1^\infty f(t)\,dt=L$ 得到。故
$A\le 2+(2/3)(2.5\log n+2.2)\le 2.5(1+\log n)$。证毕。

### 4.2　一个不用选取单个区间外余数的候选

定义

$$
 k=1+\left\lceil\log_2(2(1+\log n))\right\rceil,\quad
 B=2^{k-1},\quad a=[-3^n]_{2^k},
$$

$$
 T=\{z\in G:z\equiv a\pmod{2^k}\},\qquad
 U=T\cap F,\qquad W=T\setminus F .
$$

$B$ 是全部奇数剩余类模 $2^k$ 的个数。$2(1+\log n)\le B<4(1+\log n)\le g/4$，最后一个不等式在 $n=7$ 成立，之后右侧增长更快。因此 $|T|=g/B\ge4$，最大代表超过 $Q-2^k\ge3Q/4>X$，故 $W$ 非空。

取如下商，无需构造 Harder–Narasimhan 过滤，

$$
 Y_*=\frac{L(P_r+S_F)}{L(P_r+S_{F\cup T})}.
 \tag{12}
$$

$P_r$ 的第一个坐标恒为 $-1$，选取 (12) 的标签时只需低位 $a$。为避免误解，所用分圆域、时间和高度仍然依赖完整的 $n$。

**定理 5。** 在 [1]、[2] 的假设下，(12) 是 $C_F(r)$ 的非零丛商，且

$$
 \begin{cases}
 \sigma(Y_*)>1.4 H^2,&\text{若 (1) 成立},\\
 \sigma(Y_*)\le\lambda,&\text{若 (1) 失败}.
 \end{cases}
 \tag{13}
$$

**证明。** $Y_*$ 是 $D_{\mathbf1_W}(r)$。第一种情形下 $r\in W$，根据 (9)、(11) 和 $M>0.99H^2$，

$$
 \sigma(Y_*)>\frac{K}{|W|}-4nH
 \ \ge\ \frac{b B\varphi(M)}c-4nH
 \ >\ \left(\frac{1.09\cdot2\cdot0.99}{0.6\cdot2.5}
               -\frac{4n}{H}\right)H^2>1.4H^2 .
$$

最后用 $n/3^n\le 7/3^7$。第二种情形下 $r\notin W$，引理 1 直接给出上界。证毕。

这里 $k=O(\log\log n)$。例如从 $n=2^{31}$ 到 $n=12\,000\,000\,000$，公式给出的 $k$ 恒为 7。低位足以选定同一个规则下的候选商，计算其次数仍可能需要全部高位。

**一个无需检验高位的次数项。** 因为 $r\in T$，无需判断它是否落在 $F$，就可在所用系统内断言

$$
 -1\le d(B_{F\cup T}(r))\le -1+\frac{12n^2}{H}.
$$

另一方面
$d(Y_*)=d(B_{F\cup T}(r))-d(B_F(r))$。要使 $\sigma(Y_*)>H^2$，精确的阈值是
$d(B_F(r))>d(B_{F\cup T}(r))+H^2\rho |W|$。直接展开 (2) 会把不确定性全部推回到 $\mathbf1_{\{r\in F\}}$。

## 5　为什么不能一概略去低位筛选

考虑所有
$$
 n=17\,325\,227+20\,030\,010j,\qquad j\ge0 .
 \tag{14}
$$

对 $p\in\{5,7,11,23,29,47,53,59\}$，逐项模幂给出
$9^{17\,325\,227}\equiv4$ 和 $9^{20\,030\,010}\equiv1\pmod p$。因此这些素数全部整除 $M$，从而

$$
 \frac{\varphi(M)}{H^2}
 <\prod_p(1-1/p)=\frac{79872}{146969}<0.544 .
$$

把推论 3 用于 $T=V$。令 $f=|F|/g\le 2(3/4)^n$。由 $n\ge50$，

$$
 \frac{\mathcal M(V)}{H^2}
 \le\frac{b}{c}\frac{\varphi(M)}{H^2(1-f)}
          +\frac1{|V|H^2}+\frac{\lambda}{H^2}
 <\frac{1.10}{0.6}\frac{0.544}{1-2(3/4)^{50}}
          +3^{-100}+\frac{50}{3^{50}}<1.
 \tag{15}
$$

故在 (14) 上，任意公共泛纤维核的商族都至少有一个区间外起点达不到阈值。即使允许任意秩和任意坐标混合，这个限制仍然成立。它对“给定起点、针对这个起点另选核”的问题没有这样的含义。它也没有给出任何原问题的反例。

## 6　精确扣除其他剩余类的影响

沿用第 4 节的 $T,U,W$。置 $F'=F\setminus T$ 及

$$
 Y_0=L(P_r+S_U)/L(P_r+S_T)=\ker(B_T(r)\to B_U(r)).
$$

**定理 6。** 有自然单射 $Y_*\hookrightarrow Y_0$。其余核为纯粹支撑在 2 上方的扭对象，长度满足

$$
 \boxed{\quad
 \frac{\ell(Y_0/Y_*)}{\rho |W|}
    =\frac{H\log2}{b g}
       \sum_{j=1}^{k-1}2^j m_j,\qquad
 m_j=\#\{f\in F:f\equiv a+2^j\pmod{2^{j+1}}\}.
 \quad}
 \tag{16}
$$

特别地，
$$
 \left|\sum_{j=1}^{k-1}2^jm_j-(k-1)|F|\right|
 \le 2^k-2 .
 \tag{17}
$$

**证明。** 单射由核的交公式给出。余核正是先验 $P_r+S_U$ 下，$S_{F'}$ 与 $S_W$ 的接触。由 [2] 局部接触公式，长度与先验无关。两组都在相同的末端时间窗，故只需计算 2 上方的同一时刻接触。

给定 $f\in F'$、$z\in W$，相对作用的模 $Q$ 坐标为 $z/f$，在另外两个坐标为 1。设 $w\mid2$。在这里可以把第 2 节的分歧上界换成等式。奇数阶单位根所在的局部扩张不分歧，加入 $\zeta_Q$ 后 $\pi=\zeta_Q-1$ 是一致化元。事实上 $(1+X)^{2^{n-1}}+1$ 在不分歧底域上是 Eisenstein 多项式，分歧指数为 $g$，整数环由 $\pi$ 在不分歧底环上生成，见 [3]。因此对惯性元素 $\gamma$，判定它属于第 $i$ 个下编号分歧群，只需对 $\pi$ 检查 $v_w(\gamma\pi-\pi)\ge i+1$。这里取 $v_w(2)=g$。

写 $d_0=\gcd(z-f,Q)$。单位根之比的阶为 $Q/d_0$，故

$$
 \sum_{i\ge0}\mathbf1_{\{\gamma\in I_{w,i}\}}
 =v_w(\gamma\pi-\pi)=\frac g{\varphi(Q/d_0)}=d_0 .
$$

使用 [2] 的同一时刻惯性交重数，乘以两侧剖面并对时间积分。相对时间为 $u$ 时，积分中的时间因子为 $H e^{-u}/b^2$。群的概率权为 $1/N$，2 上方的位权之和为 1。于是这对标签贡献

$$
 \frac{cH\log2}{N b^2 g}\gcd(z-f,Q).
$$

由于 $z\equiv a\pmod{2^k}$ 而 $f\not\equiv a\pmod{2^k}$，对固定 $f$，所有 $z\in W$ 给出同一个 $d_0=2^{v_2(a-f)}$。先对 $z$ 求和，再按 $v_2(a-f)$ 分组，得到 (16)。

最后，$F$ 是前 $|F|$ 个正奇数。所指定的一个奇剩余类在每 $2^j$ 个连续奇数中恰有一个元素，故 $|m_j-|F|/2^j|\le1$。求和得到 (17)。实际计算只需取
$u_j=[a+2^j]_{2^{j+1}}$ 及 $m_j=\lfloor(2|F|-1-u_j)/2^{j+1}\rfloor+1$。证毕。

### 一个剩余次数的充分条件

由 (16) 和 $r\in T$，有精确等式

$$
 d(Y_*)=e(\mathbf1_T)-1-d(B_U(r))-\ell(Y_0/Y_*).
 \tag{18}
$$

因此对 $n\ge7$，只要能独立证明

$$
 \boxed{\qquad d(B_U(r))\ge-1/4,\qquad
 U=\{a+2^k j: j\ge0,\ a+2^k j<X\},\qquad}
 \tag{19}
$$

就足以推出原等式。确实，由 (3)、次可加性和 [1] 的 $H/\varphi(M)<6n/H$，

$$
 e(\mathbf1_T)\le 12n^2/(BH)<0.034 .
$$

其中 $B\ge8$，$n^2/3^n$ 从 $n=7$ 起递减。由定理 5 证明中的界，
$H^2\rho|W|<1/1.4388<0.696$。若有 (19)，则 (18) 给出
$-d(Y_*)>0.75-0.034=0.716>H^2\rho|W|$。由引理 1，$r\notin F$。

反过来，若 (1) 成立，则 $r\notin U$，由 (2) 有 $d(B_U(r))=e(\mathbf1_U)\ge0$。故 (19) 仍与原问题等价。它的用处是把需要控制的集合精确限定到一条等差数列的初段，并给出其他剩余类的全部修正。它没有提供对这条数列内部真实接触的独立估计。

例如 $k=7$ 时，奇数分为 64 个剩余类，$|U|$ 与 $|F|/64$ 相差不到 1。但同余条件 $r\equiv a\bmod 128$ 本来就可直接计算。把候选集缩到这一类没有排除任何满足已知低位条件的余数。新得到的定量信息是其余 63 类的修正量，以及不指定高位时各投影可保证的斜率界。

## 7　结论的适用范围与复算

这里的分块结果可以检验拟议的商构造。若一个投影在删去任一坐标后仍满秩，引理 1 和定理 2 就足以否决它。若想对一批起点同时保证负平均斜率，则可以先用 (10) 评估能否越过目标。第 4 节给出一个无需先猜出完整余数的整块商，第 6 节精确计算了它与单一剩余类问题的差。

尚缺的步骤是对 (19) 作独立估计，或直接证明 (12) 的负平均斜率超过 $9^n$。任何直接把 (2) 中的 $w_r$ 认作零的做法都预设了所求结论。式 (15) 的无穷数列只限制特定的统一投影方案。

配套程序 Waring_SAC_Block_Quotients_Check.py 用整数、分数及带误差上界的对数级数检查低位参数、(11) 的实例、(14) 的整条等差数列证书与 (16) 的逐对求和。另在有限域矩阵模型中检查 (5)、(6) 及权重补足的秩不等式。复算包括 6,231 个非零线性映射、240 个剩余类块和 5,372,268 对标签。矩阵实验只检验线性代数，不计算 SAC 丛、实际斜率或上同调。

## 参考资料

1. 项目前稿《从局部接触到全局斜率商的零秩与满秩判据》，Waring_SAC_Global_Degree_20261228.md，第 2 至 5 节，2026 年 12 月 28 日。
2. OpenAI，*Synthetic arithmetic cohomology I. Construction and Riemann–Roch*，2026 年 12 月 25 日预印本。源码固定版本的[有理截面、饱和与归一化](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L10605)、[谱次数公式](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L17363)、[系统假设和水平核](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19625)、[局部接触与惯性群](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19724)、[局部消去界](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21387)、[同时限制](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21868)。第 3 节的对角比较和第 4 至 6 节的数值判据是本篇的推导。
3. [Local field extensions](https://archive.math.arizona.edu/cais/Prelim/LocalFieldExt.pdf)，例 1.3、定理 2.4，关于不分歧扩张、全分歧扩张和一致化元。
