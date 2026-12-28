# 从局部接触到全局斜率商的零秩与满秩判据

研究短稿　2026 年 12 月 28 日

## 摘要

上篇《华林取整问题的固定深度判据与逐步满射》在 3 上方给出一个局部映射。本篇在分圆域的标签中加入两个辅助模数，使一个全局商的长度精确等于 0 或 1。再从**全体奇数标签**构造一个 Harder–Narasimhan 斜率商。它的定义无需指定短区间。对任意标签子集，相关水平核到这个商的映射在泛纤维上只有零秩和满秩两种可能。证明中最重要的是控制末端各标签在 2 上方的野分歧，单靠总次数的小误差只能得到近似结论。第 5.1 节进一步将取整问题化为寻找平均斜率低于 $-9^n$ 的非零丛商。

本篇在文献 [1] 的范畴、限制系统及其定理成立的前提下推导。第 2 节的同余隔离、第 4 节的分歧计数和第 6 节的素数选取可单独检验。文中没有独立验证 [1] 的基础结果，也没有证明原取整等式对所有指标成立。

## 1　记号与目标

设 $n\ge4$，记

$$
 Q=2^n,\quad H=3^n,\quad X=H/Q,\quad G=(\mathbb Z/Q\mathbb Z)^\times,
 \quad g_*=|G|=Q/2 .
$$

取 $[z]_Q$ 为最小非负代表，令

$$
 F=\{z\in G:[z]_Q<X\},\qquad r=[-H]_Q=Q\lceil X\rceil-H .
$$

因 $X$ 不是整数且 $(H-1)/(Q-1)>X$，等式

$$
 \left\lfloor\frac{H-1}{Q-1}\right\rfloor=\lfloor X\rfloor
 \tag{1}
$$

失败等价于 $H-1\ge (Q-1)\lceil X\rceil$，即 $r\le\lceil X\rceil-1$，也就是 $r\in F$。以下不要求 $n$ 是最小反例。

**主要结论。** 在第 2 至 5 节给出的系统内，存在一个由 $n$ 决定、构造时不需要输入 $F$ 或 $r$ 的非零斜率商 $Z$，以及一族自然映射 $\pi_U:L(P+S_U)\to Z$。对每个 $U\subseteq G$，

$$
 \boxed{\quad
 \frac{\operatorname{rk}\operatorname{im}\pi_U}{\operatorname{rk}Z}
 =\begin{cases}
 0 & r\in U,\\
 1 & r\notin U .
 \end{cases}\quad}
 \tag{2}
$$

分母为正将另行证明。满秩仅指泛纤维满射，整格上的余核仍可能有扭。取 $U=F$，等式 (1) 成立当且仅当 $\pi_F$ 有正秩。这个等价判据的悬而未决之处是如何独立证明正秩。

## 2　两个辅助模数与全局长度

取

$$
 M_-=H-2,\quad M_+=H+2,\quad M=M_-M_+,\quad D=QM,\quad
 E=\mathbb Q(\zeta_D),\quad \mathcal G=(\mathbb Z/D\mathbb Z)^\times .
$$

三个模数 $Q,M_-,M_+$ 两两互素。特别地，两个奇数的公因子整除 4。令

$$
 N=|\mathcal G|=g_*\varphi(M),\qquad
 \iota(z)=(z,-2,2)\in\mathcal G
$$

采用中国剩余定理的坐标。这里 $N$ 是扩大后的群阶。$\iota$ 是集合嵌入，$\iota(r)=[-H]_D$。域 $E$ 没有实嵌入，且 $3\nmid D$。

采用 [1] “Local intersection multiplicities” 的全部系统假设，包括闭强扩张、在共尾的更高层上有相容的限制族，以及该文的限制公理。先验为零，无附加点条件。宽度 $W=2$，$T=T(2)$ 是中性丛。记 $L(Y)$ 为水平条件 $Y$ 的核，以单条带乘子为 1 的单位计秩、次数与长度。积分中 $dg$ 是 $\mathcal G$ 上的概率测度。写

$$
 b=\log 3,\quad \alpha=\log(5/2)<b,\quad c=1-e^{-\alpha}=3/5,
 \quad T_0=\log H,\quad h(u)=e^{-u}\mathbf1_{(0,\alpha)}(u) .
$$

令

$$
 P(t,g)=\frac N c h(t)\mathbf1_{\{g=-1\}},\qquad
 S_U(t,g)=\frac1b h(t-T_0)\mathbf1_{\{g\in\iota(U)\}} .
 \tag{3}
$$

两窗闭支撑相距为正，断点取较小单侧极限。写 $\mu(Y)=\int Y\,dt\,dg$，$\nu(Y)=\int e^tY\,dt\,dg$。令 $\rho=c/(bN)$，$K=1/\rho$，则

$$
 \mu(P)=1,\quad \nu(P)=\alpha/c,\quad
 \mu(S_U)=\rho|U|,\quad \nu(S_U)=\frac{\alpha H|U|}{bN}.
$$

总质量小于 2。代价是 $P$ 的高度为 $N/c$，随层数增长，不能对这一族直接套用只对固定剖面成立的渐近式。

**命题 1。** 记 $J_U=T/(L(P)+L(S_U))$。则

$$
 \ell_w(J_U)=\beta_w\mathbf1_{\{w\mid3\}}\mathbf1_{\{r\in U\}},
 \qquad \ell(J_U)=\mathbf1_{\{r\in U\}},
 \qquad \beta_w=\frac{[E_w:\mathbb Q_{w|_{\mathbb Q}}]}{N}.
 \tag{4}
$$

**证明。** [1] 的局部接触公式在此为

$$
 \ell_w(J_U)=\beta_w\int e^tP(t,g)
       \left(\int S_U(t+v,gz)\,d\gamma_w(v,z)\right)dt\,dg .
$$

无穷位的相对标签只能为 $1$ 或复共轭 $-1$，两个辅助坐标使末端标签都避开了 $\pm1$。有限位 $w\mid p$ 只需考察正时间原子。它们在 $v=\log m$、$m=p^k$、$k\ge1$ 处质量为 $\log p$，均匀分布在算术 Frobenius 的 $k$ 次幂的惯性陪集上。每个与 $p$ 互素的模数坐标上，$z$ 都等于 $m$ 的剩余类。

两窗接触要求

$$
 \frac{2H}5<m<\frac{5H}2,\qquad -z\in\iota(U).
$$

因此在与 $p$ 互素的每个辅助模数上都有 $m\equiv H$。

- 若 $p=2$，则 $M\mid m-H$，而 $|m-H|<3H/2<M$，迫使 $m=H$，与奇偶性矛盾。
- 若 $p$ 为奇素数，至少一个辅助模数 $M_i$ 与 $p$ 互素。$m,H$ 同为奇数，故 $2M_i\mid m-H$。由 $|m-H|<3H/2<2(H-2)$ 得 $m=H$。这也处理了 $p$ 在另一个辅助模数处分歧的情形。

剩下 $p=3,k=n$，此处不分歧，末端恰为 $\iota(r)$。去掉 $\beta_w$ 后的接触量为

$$
 \frac N c\frac1N\frac1b\, b\int_0^\alpha e^{-t}\,dt=1 .
$$

对 $w\mid3$ 有 $\sum\beta_w=1$，由局部长度可加性即得 (4)。证毕。

从而 $L(S_F)\to T/L(P)$ 在整格上满射等价于 (1)。以下转向一个能在泛纤维上区分两种情形的商。

## 3　给末端商的次数一个显式上界

定义

$$
 A_U=T/L(S_U),\qquad B_U=L(P)/L(P+S_U).
$$

由水平核的交公式得到正合列

$$
 0\longrightarrow B_U\longrightarrow A_U\longrightarrow J_U
 \longrightarrow0,\qquad \operatorname{rk}B_U=\operatorname{rk}A_U=\rho|U| .
 \tag{5}
$$

$A_U$ 是中性丛的商，所有斜率非负。记次数为 $d$，置 $e_U=d(A_U)$。由 [1] 的谱次数公式及 (4)，

$$
 e_U=(2-\mu(S_U))\nu(S_U)+\mathcal E(S_U),\qquad
 d(B_U)=e_U-\mathbf1_{\{r\in U\}} .
 \tag{6}
$$

**引理 2。** 对 $n\ge4$，有

$$
 0\le e_U\le \frac{2nH|U|}{N}
       \le \epsilon_1 |U|,\qquad
 \epsilon_1=\frac{12n^2}{g_*H},\qquad 0<\rho<1/H .
 \tag{7}
$$

特别地 $e_G\le12n^2/H$，$e_F\le24n^2/4^n$。

**证明。** 先估计解析部分。令 $\theta=H|U|/N$，平衡化的函数为

$$
 f(t,g)=e^{t/2}S_U(t,g)=\frac{\sqrt H}{b}v(t-T_0)\mathbf1_{\iota(U)}(g),
 \qquad v(u)=e^{-u/2}\mathbf1_{(0,\alpha)}(u).
$$

时间 Fourier 变换取核 $e^{-iu\xi}$。由直接积分和 Plancherel 公式，

$$
 |\widehat v(\xi)|\le\min(1,2/|\xi|),\qquad
 \int|\widehat v(\xi)|^2\frac{d\xi}{2\pi}=c .
$$

在 $|\xi|=1$ 处分开积分，大于 1 时用 $\log(2+|\xi|)\le\log3+\log|\xi|$，得到

$$
 \int|\widehat v(\xi)|^2\log(2+|\xi|)\frac{d\xi}{2\pi}
 \le\frac{\log3+4(\log3+1)}{\pi}<4 .
$$

群为阿贝尔群，各特征的导子至多为 $D$。按 [1] 的 $Y_\chi$ 归一化，

$$
 \Re\frac{Y'_\chi}{Y_\chi}(1/2+i\xi)
 \le \tfrac12\log D+1+\tfrac12\log(2+|\xi|).
$$

确实，对 $z=(1/2+a+i\xi)/2$，$a\in\{0,1\}$，应用 [2] 的级数
$\psi(z)=-\gamma+\sum_{j\ge0}(1/(j+1)-1/(j+z))$。取 $L=\lceil1+|\xi|\rceil$。前 $L$ 项实部之和至多 $1+\log L$，余项绝对值至多
$|z-1|\sum_{j\ge L}1/(j(j+1))\le1$。结合 $\Gamma_{\mathbb R}'/\Gamma_{\mathbb R}$ 中的 $-\tfrac12\log\pi$ 项即得。

[1] 显式公式中的素数和带负号，因 $f\ge0$ 可在求上界时舍去。对群变量使用概率测度下的 Plancherel 公式，得到

$$
 \mathcal E(S_U)
 \le \mu(S_U)\nu(S_U)+\frac{\theta}{b^2}
       \left[c\left(\tfrac12\log D+1\right)+2\right].
$$

代入 (6)，其中的质量乘积恰好抵消，于是

$$
 e_U\le \theta\left[\frac{2\alpha}b+
   \frac{c(\tfrac12\log D+1)+2}{b^2}\right]\le 2n\theta .
$$

末步用 $\log D<3n$、$\alpha<1$、$b>1.09$ 以及
$2+(0.9n+2.6)/1.09^2<2n$ 对 $n\ge4$ 成立。

最后，由 Euler 乘积及调和和估计，

$$
 \frac{M}{\varphi(M)}
 =\prod_{p\mid M}(1+1/p)\prod_{p\mid M}(1-1/p^2)^{-1}
 \le 2\sum_{d\mid M}\frac1d\le2(1+\log M).
$$

利用 $M>0.99H^2$、$\log M<2.2n$，可得 $H/\varphi(M)<6n/H$。这证明了 (7)，其中 $\rho<1/H$ 也由 $6n<g_*H$ 推出。再用 $|F|\le X$ 即得最后的估计。证毕。

## 4　末端标签间只有 2 上方的接触

以下将单元素下标 $\{z\}$ 简写为 $z$。设

$$
 A=A_G,\quad B=B_G,\quad
 C_U=\ker(B\to B_U)=L(P+S_U)/L(P+S_G).
$$

若 $r\in U$，则 $C_U\subseteq C_r$。我们先控制 $C_r$ 的全部斜率。仅由 (6) 控制它的次数不够，因为一个小秩部分仍可有很大的负斜率。

**引理 3。** 令 $\lambda=nH\log 2/b$。对 $n\ge4$，

$$
 \mu_{\min}(C_r)\ge-\lambda,\qquad \lambda<K/2 .
 \tag{8}
$$

这里 $\mu_{\min}$ 表示斜率下界，与剖面质量 $\mu$ 区分。

**证明。** 由 (5) 对 $G$ 和 $\{r\}$ 的自然交换图，$J_G\to J_r$ 满射，两端扭长度同为 1，故为同构。于是

$$
 C_r\simeq\ker(A\to A_r)=L(S_r)/L(S_G).
$$

令 $V=G\setminus\{r\}$。交公式给出另一条正合列

$$
 0\to C_r\to A_V\to T/(L(S_r)+L(S_V))\to0 .
 \tag{9}
$$

最后这个接触的两组标签互不相交，尽管时间窗相同，在离散群坐标上仍有正距离。

无穷位的相对标签不能为 $1$ 或 $-1$。有限位的非零时间差要求 $p^k<5/2$，只可能是 2。此时相对标签在两个辅助坐标上均为 1，却须等于 $2$ 或 $2^{-1}$，矛盾。时间差为零时，奇素数的惯性群固定模 $Q$ 坐标，不能连接不同的奇数标签。因此 (9) 的扭商只支撑在 2 上方。

取 $w\mid2$，写 $e$ 为分歧指数，赋值归一化为 $v_w(2)=e$。两个同一轨道且时刻相同的不同标签 $x,y$ 的比为非平凡惯性元素 $\sigma$。由 [1] 的惯性公式，交重数为

$$
 M_w(x,y)=\frac{(\log 2)e^t}{e}
                 \sum_{i\ge0}\mathbf1_{\{\sigma\in I_{w,i}\}},
$$

其中 $I_{w,i}$ 是下编号分歧群。因 $\sigma$ 在模 $Q$ 坐标上非平凡，$\sigma(\zeta_Q)/\zeta_Q$ 是某个阶 $2^j$ 的本原单位根 $\xi$，$j\ge1$。由 $\Phi_{2^j}(1)=2$，$1-\xi$ 在整数环中整除 2。若 $\sigma\in I_{w,i}$，按定义有

$$
 i+1\le v_w(\sigma(\zeta_Q)-\zeta_Q)
      =v_w(1-\xi)\le e .
$$

还可以按单位根的阶求和。所有本原 $2^j$ 次单位根对应的 $1-\xi$ 有相同赋值，因为取奇次幂及其逆次幂都给出整除关系。它们的乘积为 2，故 $v_w(1-\xi)=e/\varphi(2^j)$。于是

$$
 M_w(x,y)\le \frac{(\log2)e^t}{\varphi(2^j)} .
$$

同一轨道中相邻的可能时刻相差 $\log2$，但辅助坐标排除了这种差，且 $2\log2>\alpha$。因此每个有贡献的轨道只需考察同一时刻。固定单标签侧 $S_r$ 后，另一侧每个相对标签对应一个不同的奇数 $a\bmod Q$，其单位根比为 $\zeta_Q^{a-1}$。非零偶数 $a-1\bmod Q$ 正好对应阶 $2^j$、$1\le j\le n-1$ 的单位根，每种阶有 $\varphi(2^j)$ 个。

乘以权重 $e^{-(t-T_0)}/b$ 后，多标签侧按 [1] 的局部消去界取和，得到至多 $(n-1)H\log2/b$。单标签侧只需取最大值，至多 $H\log2/b$。两侧之和 $\lambda$ 足以消去 (9) 在各个 $w\mid2$ 的接触。这里利用了其中一侧只有一个标签。

由 [1] 的同时限制公式，

$$
 A_V[-\lambda]_{\{w\mid2\}}\subseteq C_r\subseteq A_V .
$$

左端表示在 2 上方每个位同时下移 $\lambda$，下移使斜率减少 $\lambda\sum_{w\mid2}\beta_w=\lambda$。$A_V$ 的斜率非负，两个包含均为满秩。对 $C_r$ 的任一丛商，左端的像在该商中满秩，缺失的扭长度非负，故该商平均斜率至少为 $-\lambda$。最后

$$
 \frac{2\lambda}{K}
 =\frac{2cnH\log2}{b^2 g_*\varphi(M)}
 <\frac{12cn\log2}{b^2H}<1
$$

由第 3 节的估计与 $n\le g_*$ 可知。证毕。

## 5　全体标签的斜率商与精确判据

在 $B=L(P)/L(P+S_G)$ 上取 Harder–Narasimhan 过滤，令

$$
 B^+=\operatorname{HN}_{\ge-K/2}(B),\qquad Z=B/B^+ .
 \tag{10}
$$

$B^+$ 是饱和子丛，$Z$ 仅保留严格低于 $-K/2$ 的斜率。构造 (10) 只使用 $P,S_G$ 与阈值 $K$。定义 $\pi_U$ 为复合

$$
 L(P+S_U)\longrightarrow L(P)\longrightarrow B\longrightarrow Z .
$$

前两箭头合成的像正是 $C_U$。

**定理 4。** 在 [1] 的上述假设下，式 (2) 对所有 $n\ge4$ 成立。更精确地，

$$
 1-2(\epsilon_1+\rho)\le
     \frac{\operatorname{rk}Z}{\rho}\le1 .
 \tag{11}
$$

左界从 $n=4$ 起为正，从 $n=7$ 起超过 $0.99$。

**证明。**

**第一步，证明 $Z$ 是 $B_r$ 的商。** 引理 3 给出 $C_r$ 的全部斜率严格高于 $-K/2$。由斜率过滤的正交性，$C_r\to Z$ 为零。如果有非零像，它既是 $C_r$ 的商又是 $Z$ 的子对象，平均斜率将同时在阈值的两侧。因而 $B\to Z$ 经 $B/C_r=B_r$ 分解。特别地 $\operatorname{rk}Z\le\rho$。这一点用到了 2 上方的消去界，无须假设各个标签在整格上直和分解。

**第二步，证明分解得到的商有足够大的秩。** 对 (5) 的单标签情形，$J_r$ 仅在 3 上方出现。此处不分歧，且两段时间窗各自长度小于 $b$。在有贡献的轨道上，每侧各有一个标签，时刻分别为 $t,T_0+t$。交重数为 $be^t$，乘以两侧权重分别得 $K$ 与 1。因此同时下移 $K+1$ 足以消去接触，得到

$$
 A_r[-(K+1)]_{\{w\mid3\}}\subseteq B_r\subseteq A_r .
$$

和引理 3 的末步相同，$B_r$ 的每个丛商的平均斜率至少为 $-(K+1)$。

设 $M_0=\operatorname{im}(B^+\to B_r)$，$p=\operatorname{rk}M_0$。第一步说明 $C_r\subseteq B^+$，故 $B_r/M_0=Z$。由斜率及次数可加性，

$$
 \begin{aligned}
 e_r-1=d(B_r)&=d(M_0)+d(Z)\\
 &\ge -Kp/2-(K+1)(\rho-p)\\
 &=-1-\rho+(K/2+1)p .
 \end{aligned}
$$

从而 $p/\rho\le (e_r+\rho)/(1/2+\rho)\le2(\epsilon_1+\rho)$。这证明 (11)。$2(\epsilon_1+1/H)$ 从 $n=4$ 起递减，在 $n=4$ 为 $50/81$，在 $n=7$ 小于 $0.01$。

**第三步，任意子集的投影。** 若 $r\in U$，则 $C_U\subseteq C_r$，故 $\pi_U=0$。若 $r\notin U$，则 $L(P+S_U)$ 到 $B_r$ 的核为 $L(P+S_{U\cup\{r\}})$。由水平核的秩公式，两者秩差恰为 $\rho$。故泛纤维上已经覆盖 $B_r$，再映入 $Z$ 就有满秩。证毕。

**推论。** 可将原问题写为一个子丛包含问题。令 $\widetilde B^+$ 为 $B^+$ 在 $L(P)$ 中的原像。则

$$
 (1)\quad\Longleftrightarrow\quad
 L(P+S_F)\not\subseteq\widetilde B^+ .
 \tag{12}
$$

由于 $Z$ 是丛，非零像具有正秩。若能在 $L(P+S_F)$ 内独立构造一个有理子对象，其像在 $Z$ 内非零，即已足够。证明 (2) 时对真实标签的定位使用了 (4)，故把 (4) 再代回 (12) 并不能证明这种子对象存在。

### 5.1　短区间的显式斜率阈值

**推论 5。** 对每个 $n\ge7$，在上述假设下，式 (1) 成立当且仅当存在一个非零丛商

$$
 C_F=\frac{L(P+S_F)}{L(P+S_G)}\twoheadrightarrow Y,\qquad
                 d(Y)<-9^n\,\operatorname{rk}Y .
 \tag{13}
$$

这里不要求事先识别 $Z$，也不要求 $Y$ 是任何指定的斜率分量。

**证明。** 先设 (1) 失败，即 $r\in F$。与引理 3 一样，$J_G\to J_F$ 为同构，故 $C_F\simeq L(S_F)/L(S_G)$。它嵌入 $A_{G\setminus F}$，余核为两组末端标签 $F$ 与 $G\setminus F$ 的接触。依第 4 节，这种接触仍只在 2 上方发生。

现在两侧都可能有多个标签。在一个有贡献的轨道上，把每个标签对另一侧所取的最大交重数用该侧交重数之和控制。两侧剖面在同一时刻的权重相等，两侧费用之和至多为跨组标签对的加权交重数之和的两倍。对每个固定的 $z\in F$，第 4 节按单位根的阶求和给出上界 $(n-1)H\log2/b$。于是同时下移

$$
 \lambda_F=2(n-1)|F|H\log2/b
$$

即可消去余核。故 $C_F$ 的任一非零丛商的平均斜率至少为 $-\lambda_F$。由 $|F|\le H/Q$，

$$
 \frac{\lambda_F}{9^n}\le \frac{2(n-1)\log 2}{2^n b}<1 .
$$

所以这种情形下 (13) 不可能成立。

再设 (1) 成立，由定理 4，$C_F\to Z$ 的像 $Y$ 是正秩的丛商，且为 $Z$ 的子对象，平均斜率至多为 $-K/2$。由 (7) 证明中的 $\varphi(M)>H^2/(6n)$，

$$
 \frac{K}{2\cdot9^n}=\frac{b g_*\varphi(M)}{2cH^2}
       >\frac{b\,2^n}{24cn}>1 .
$$

最后一式在 $n=7$ 已成立，其后 $2^n/n$ 递增。这就给出了 (13)。证毕。

这两侧的界相隔很远。若失败，任何商的负平均斜率至多为 $2(n-1)(9/2)^n\log2/b$。若成立，则至少一个商的负平均斜率超过 $b\,18^n/(24cn)$。产生这种间隔付出了扩大分圆层和提高 $P$ 的高度的代价。阈值 $9^n$ 用于区分两种情况，不能直接解释为原问题中的实数距离下界。

### 5.2　只添加一个标签的商能否奏效

对 $z\notin F$ 考察最直接的候选

$$
 Y_z=L(P+S_F)/L(P+S_{F\cup\{z\}}).
$$

它确为 $C_F$ 的商，秩为 $\rho$。对 $n\ge7$，有

$$
 d(Y_z)<-9^n\rho\quad\Longleftrightarrow\quad z=r .
$$

若 $z=r$，由 $B_{F\cup\{z\}}\to B_F$ 的核及 (6) 可知
$d(Y_z)=e_{F\cup\{z\}}-e_F-1\le12n^2/H-1<-1/2$，并且 $9^n\rho<1/2$。若 $z\ne r$，$Y_z$ 嵌入 $A_z$，余核是 $P+S_F$ 和 $S_z$ 的接触。$P$ 与 $S_z$ 在任何位均无接触，余下部分只发生在 2 上方。那里 $P$ 与 $S_z$ 不在同一个活跃轨道，理由与命题 1 对 $p=2$ 的排除相同。因此按第 4 节单标签估计，下移 $\lambda$ 已足够，且 $\lambda/9^n=n\log2/(bH)<1$。

这给出一种具体的循环论证风险。若构造时只挑一个短区间外的标签，再靠接触公式证明其达到阈值，便需要先找到真实标签并确认它在区间外。更有意义的目标是从整体区间条件构造商，并用不含这一成员判定的估计控制其次数。

## 6　整体平移给出的限制

下面检验只控制末端大小及其自身谱能量的想法。对任意非空 $U$，取 $g_0\in\iota(U)$，令 $m_0=(H-3)/2$。Bertrand 定理 [3] 给出素数

$$
 m_0<p<2m_0=H-3 .
$$

$p$ 为奇数，$p>(H+2)/3$ 且 $p<H-2$，故不整除任一奇数 $H\pm2$，从而 $p\nmid D$。取 $\tau=(-p)g_0^{-1}\in\mathcal G$，把 $\iota(U)$ 整体平移到 $\tau\iota(U)$，其他数据不变。用波浪号表示平移后的对象。

平移保持时间剖面、标签个数、两种质量和自身谱能量。最后一项可由每个特征的 Fourier 系数只乘以模为 1 的常数看出。因此 $d(\widetilde A_U)=e_U$。但是新集合含有 $-p$。置 $q=p/H>0.49$，只计算素数 $p$ 的一次幂在全部 $w\mid p$ 的贡献，已有

$$
 \ell(\widetilde J_U)\ \ge\
 \frac{\log p}{bcq}\int_{-\log q}^{\alpha}e^{-t}\,dt
 =\frac{\log p}{bc}\left(1-\frac{2}{5q}\right)
 >\frac{n-1}{4}.
 \tag{14}
$$

最后用到 $p>H/3$ 与 $(1-2/(5\cdot0.49))/c>1/4$。因此 $d(\widetilde B_U)<e_U-(n-1)/4$。尤其当 $U$ 是单元素集合时，$e_U\le\epsilon_1$，从 $n\ge5$ 起 $\widetilde B_U$ 的平均斜率严格低于 $-K/2$。

这个例子给出一项具体限制。对相同数量的末端标签，单看 $\mu,\nu,\mathcal E$ 无法普遍保证相对 $P$ 的接触消失。平移改变了辅助坐标，所以此例不否定利用原坐标与短区间位置的估计，也没有断言平移后仍使用同一个 $Z$。

## 7　还要证明什么

1. 全局化的收益是去掉多素位接触叠加的不确定性。命题 1 在整个层上只留下一个单位的可能长度。
2. 斜率商的收益是可以先固定测试目标，再改变 $U$。引理 3 保证其余标签不会在这个商上形成小的残留像。式 (11) 衡量目标的秩与单标签秩之比，不衡量猜想成立的概率。
3. 仍需要利用 $F$ 的有序区间结构来证明 (12) 或 (13)。一个可直接检验的构造目标是找到 $L(P+S_G)\subseteq L'\subsetneq L(P+S_F)$，使 $L(P+S_F)/L'$ 为正秩丛且满足 (13)。若其次数估计直接用到 (4) 中尚待确定的指示函数，则仍会回到原问题。本篇没有改善已知全指标距离下界，没有排除新的孤立反例。

配套程序使用整数与分数核对同余隔离、分歧计数上界、参数不等式及平移对照。它没有实现 SAC 范畴、计算真实的斜率过滤或核验其预印本基础。

## 参考与依赖

[1] OpenAI，*Synthetic Arithmetic Cohomology I: Construction and Riemann–Roch*，GitHub 预印本，2026 年 12 月 25 日版本。以下链接固定到同一份源码。

- [因子与外部输入](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1816)、[显式公式](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1992)、[位移测度](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2152)。
- [有理子对象与归一化](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L10605)、[移位对斜率的作用](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L15276)、[斜率过滤的使用](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L16579)、[谱次数公式](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L17363)。
- [系统假设与接触定义](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19625)、[局部接触](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19724)、[惯性与下编号](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19766)。
- [每个图上的局部消去界](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21387)、[位分解](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21784)、[同时限制与下移](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21868)。

[2] NIST DLMF，[式 5.7.6，digamma 函数级数](https://dlmf.nist.gov/5.7#E6)。

[3] MathWorld，[Bertrand’s Postulate](https://mathworld.wolfram.com/BertrandsPostulate.html)。
