# 华林取整问题中有理重根的二次展开与两组纯幂逼近

2026 年 12 月 30 日 · 研究续稿，待独立审阅

**主要进展。** 在前稿的次数和高度范围内，第四权的非零共同二次式若有有理重根，沿该根再展开时，若得到第二个二次式，它不可能有两个不同的有理根。若第二次仍为重根，则紧随其后的系数在新根处必定非零。由此可确定根分开的尺度。对实二次无理根，则得到两条只含纯幂和低高度整数的必要逼近式，两个根号必须取同一符号。

本稿也处理第四权全部消失的情况。在一段明确的误差范围内，第五权的首个非零多项式同样服从上述限制。若第四、第五权同时消失，以下分析不提供排除。**尚未证明原猜想，也没有提高全指标的无条件距离下界。**

## 1　设定与结论

沿用前稿 [1]。设整数 $n\ge30000$ 发生取整失败。具体地，

$$
X_j=(3/2)^j,\quad V_j=\lceil X_j\rceil,\quad E_j=2^jV_j-3^j,\qquad
\left\lfloor\frac{3^n-1}{2^n-1}\right\rfloor\ne\lfloor X_n\rfloor
\iff E_n<V_n .
$$

置

$$
\begin{gathered}
d=v_2(V_n)+1,\quad b=n+d,\quad A=2^{b-1},\quad B=3^b,\quad
q=3^d V_n/2^{d-1},\quad U=Aq-B=3^d E_n,\\
Q=B/A,\quad z=1/Q,\quad\theta=A/Q,\quad
\lambda=q-Q=U/A,\quad \beta=Q\lambda=U/\theta .
\end{gathered}
$$

假设 $n/b\ge0.892$。允许关系指非零 $F\in\mathbb Z[S,T]$，总次数至多 128，通常系数高度至多 $H=2^{0.025b}$，且 $F(V_b/X_b,V_n/X_n)=0$。记 $M=2^{60}H$，并写

$$
F(1+X+Y,1+Y)=\sum g_{ij}X^iY^j,\qquad
P_k(W)=\sum_{i+2j=k} g_{ij}W^j.
$$

在指定点上 $X=z,\ Y=z^2\beta$，故 $\sum_k z^kP_k(\beta)=0$。前稿已给出所有关系的 $P_0=P_1=P_2=P_3=0$。以下分两种情况选取 $k$。

- 若有非零 $P_4$，取 $k=4$。
- 若所有 $P_4=0$，但有非零 $P_5$，取 $k=5$。

每次固定一条 $P_k\ne0$ 的关系，记

$$
P=P_k,\quad R=P_{k+1},\quad S_*=P_{k+2},\quad L=P_{k+3}.
$$

变量名 $S_*$ 用于区别于原多项式的第一变量。$\|x\|$ 表示到最近整数的距离。

### 定理一　首个有理重根的去向

设

$$
P(W)=a(W-\rho)^2,\qquad \rho=p/r,\quad (p,r)=1,\quad r>0 .
$$

则 $0<p,r\le\sqrt M$，且只可能出现下列三种情况。

| 条件 | 推出的限制 |
| --- | --- |
| $R(\rho)\ne0$ | $aR(\rho)<0$，且 $\beta-\rho$ 的大小由式 (5) 控制 |
| $R(\rho)=0$，第二个二次式有不同根 | 两根均为实二次无理数 |
| $R(\rho)=0$，第二个二次式有重根 $\sigma$ | $aK(\sigma)<0$，且 $\beta-\rho-z\sigma$ 的大小由式 (12) 控制 |

其中第二个二次式及下一项为

$$
\begin{aligned}
J(D)&=aD^2+R'(\rho)D+S_*(\rho),\\
K(D)&=\tfrac12 R''(\rho)D^2+S_*'(\rho)D+L(\rho).
\end{aligned}
\tag{1}
$$

两种重根后的分离分别带有 $Q^{-1/2}$ 与 $Q^{-3/2}$ 的因子。式 (5)、(12) 还保留依赖系数的乘子，不能将乘子默认为绝对常数。

### 定理二　纯幂的必要条件

有理重根必须通过下表的相应检验。表中 $Q^2=4(9/4)^b$，$\theta=4^{b-1}/3^b$。

| 情形 | 必须满足的条件 |
| --- | --- |
| $R(\rho)\ne0$ | $2^{-0.314b}<\lVert rQ^2\rVert<2^{-0.258b}$ |
| $R(\rho)=0$ | $\lVert rQ^2\rVert<2^{-0.530b}$ 且 $\lVert p\theta\rVert<2^{-0.115b}$ |

若 $P=aW^2+cW+e$ 为实不可约二次式，令 $\Delta=c^2-4ae>0$。则存在**同一个** $\varepsilon\in\{-1,1\}$ 使

$$
\boxed{\displaystyle
\|aQ^2+\varepsilon\sqrt\Delta\|<2^{-0.476b},
\qquad
\|(-c+\varepsilon\sqrt\Delta)\theta\|<2^{-0.061b}.}
\tag{2}
$$

这里 $|a|,|c|,|e|\le M$，$0<\Delta\le5M^2$。检验不需要事先知道 $E_n$。没有证明这些必要条件对每个大 $b$ 都不成立。

### 定理三　不同关系的相容性

若首项 $P$ 为实不可约二次式或有理重根式，令 $P_G,R_G,S_G,L_G$ 来自同一指标的任意另一允许关系，$a_G=[W^2]P_G$，允许 $a_G=0$。则

$$
aP_G=a_G P,\qquad P\mid (a R_G-a_G R)\quad\text{于 }\mathbb Q[W].
\tag{3}
$$

若 $\rho$ 为重根且 $R(\rho)=0$，则 $R_G(\rho)=0$。以同一个 $\rho$ 按式 (1) 定义 $J_G,K_G$，有 $aJ_G=a_G J$。若 $J$ 也有重根 $\sigma$，还有 $aK_G(\sigma)=a_G K(\sigma)$。

这比首项成比例多控制了一阶。即便把两条关系相减时系数高度会上升，以下证明也能直接处理升高后的系数。

### 定理四　第四权全部为零时

当 $k=5$ 且 $\beta\le\sqrt M/2$，非零 $P_5$ 只能是实不可约二次式或有非零有理重根的二次式。因此定理一至三的相应部分都适用。这个误差条件等价于

$$
E_n\le \frac{\theta\sqrt M}{2\cdot3^d}.
$$

在此范围之外，若已知首个 $P_5$ 具有上述两种类型之一，定理一至三仍适用。本稿不排除较大 $\beta$ 下的其它首项类型。

## 2　首项和尾项

由 [1] 的坐标及系数界，

$$
\begin{gathered}
0<\lambda<2^{1-0.04583b},\qquad \beta>2^{-0.21504b},\qquad (U,A)=1,\\
2^{0.58496b}<Q<2^{1+0.58497b},\qquad
\theta/Q<2^{-3-0.16992b},\qquad M\le2^{0.027b},\\
Q>M^{21.6},\qquad\theta>M^{15},\qquad
2^{30} M^6\theta/Q<1,\\
\sum |g_{ij}|\le C_0=2^{216}H,\qquad |g_{ij}|\le M\quad(i+2j\le9).
\end{gathered}
$$

其中 $\beta$ 的下界经 [1] 使用 Habsieger 的显式定理 [2]。若 $P$ 恰为二次式，则一定有 $\beta<4M$。否则 $|P(\beta)|\ge\beta^2/2$，而全部后项在除以 $z^k$ 后至多为 $C_0\beta^3 z$，由 $C_0\lambda<1/2$ 得矛盾。这里利用了 $k\le5$ 及 $\sqrt\beta z<1$。

令 $T_0=\max(1,\beta)$。当 $\beta\le4M$ 时，每一条关系都满足

$$
\begin{aligned}
0&=P(\beta)+zR(\beta)+z^2 S_*(\beta)+z^3L(\beta)+E,\\
|E|&\le8 M T_0^4 z^4,\qquad |P(\beta)|\le8M T_0^3 z,\qquad
|P(\beta)+zR(\beta)|\le8 M T_0^3 z^2 .
\end{aligned}
\tag{4}
$$

事实上 $R,S_*$ 至多三次，$L,P_{k+4}$ 至多四次，且权至多九。更高权之和至多 $C_0 T_0^5 z^5$，被上述余量吸收。若 $P\ne0$ 且 $\beta<1/(4M)$，最低非零项给出 $|P(\beta)|\ge\beta^2/2>8M/Q$，矛盾。故此后有 $\beta\ge1/(4M)$。

## 3　沿有理重根再展开

由本原分解，$P=l(rW-p)^2$，其中 $l$ 是非零整数。于是 $a=lr^2$，记 $T=\max(1,|\rho|)$，则 $rT\le\sqrt M$。置 $\delta=\beta-\rho$。式 (4) 先给出 $|\delta|\le32M^2\sqrt z<1/(8M)$。因此 $\rho>0$，$T_0\le2T$，继而

$$
r|\delta|\le8\sqrt{MT^3 z}.
$$

### 3.1　下一项在重根处非零

若 $R(\rho)\ne0$，则 $|R(\rho)|\ge r^{-3}$。由 (4)，

$$
|aQ\delta^2+R(\rho)|\le20MT^2|\delta|+64MT^3 z<\tfrac12|R(\rho)|.
$$

最后一步代入 $T,r\le\sqrt M$ 及 $Q>M^{21.6}$ 即得。因此 $aR(\rho)<0$，并且

$$
\frac{|R(\rho)|}{2|a|Q}
\le(\beta-\rho)^2\le
\frac{3|R(\rho)|}{2|a|Q}.
\tag{5}
$$

### 3.2　下一项在重根处也为零

设 $R(\rho)=0$，令

$$
\gamma=Q(\beta-\rho),\qquad V=\frac{M T^2}{\sqrt{|a|}}.
$$

这里 $V$ 为本节的估计量，区别于取整商 $V_j$。有 $T^2\le V$，$rV\le M^2$。式 (4) 给出

$$
|a|\gamma^2\le20MT^2|\gamma|+64MT^3,\qquad |\gamma|\le32V .
\tag{6}
$$

把 $\beta=\rho+z\gamma$ 代入 (4) 并除以 $z^2$，得到

$$
|J(\gamma)+zK(\gamma)|\le2^{22}M V^3 z^2,\qquad
|J(\gamma)|\le2^{16} MT V^2 z.
\tag{7}
$$

为核对余项，除以 $z^2$ 后，未纳入 $J+zK$ 的部分恰为

$$
z^2[W^3]R\,\gamma^3+
\tfrac12z^2 S_*''(\rho)\gamma^2+
z^3[W^3]S_*\,\gamma^3+
z[L(\beta)-L(\rho)]+E/z^2.
$$

由 (6) 与 $|L'|\le64MT^3$（在两点之间）即得第一界。第二界再用 $|R''(\rho)/2|\le4MT$、$|S_*'(\rho)|\le20MT^2$、$|L(\rho)|\le5MT^4$。

### 3.3　排除第二次展开中的有理单根

由于 $R(\rho)=0$，存在整数多项式 $R_0$ 使 $R=(rW-p)R_0$。因此 $rR'(\rho)$ 为整数，且 $r^3S_*(\rho)$ 为整数。写 $\tau=R'(\rho)$，则

$$
r^3J\in\mathbb Z[D],\qquad r^2(\tau^2-4aS_*(\rho))\in\mathbb Z.
$$

由 (7) 得 $4|aJ(\gamma)|<r^{-2}$，故 $J$ 的判别式非负。

下面证明一个更强的排除式。只要 $\sigma$ 为有理数且 $ar^3\sigma$ 为整数，就有

$$
|\gamma-\sigma|>2^{27} r M T V^2 z .
\tag{8}
$$

反设不等式不成立，构造

$$
I=ar^3\{\rho(qU-A\rho)-\sigma U\}\in\mathbb Z.
$$

若 $I=0$，则 $U\mid Aarp^2$，从而 $U\mid arp^2$。这不可能，因为 $0<|arp^2|\le M^{5/2}$，而 $U=\theta\beta\ge\theta/(4M)$。

另一方面，利用 $q=Q+\beta/Q$ 和 $U=\theta\beta$ 得到精确恒等式

$$
I=ar^3\theta\{\beta(\gamma-\sigma)+(\rho\beta^2-\gamma^2)z\}.
\tag{9}
$$

代入反设的上界及 (6)，得

$$
0<|I|\le 2^{30}|a|r^4MT^2 V^2\theta z
=2^{30}r^4 M^3T^6\theta z
\le2^{30}M^6\theta z<1 .
$$

这里保留 $rT\le\sqrt M$ 很重要。式 (8) 得证。

若 $J$ 有两个不同的有理根，取距 $\gamma$ 最近的 $\sigma$。由有理根定理，$ar^3\sigma$ 为整数。且 $|J'(\sigma)|\ge1/r$，故 $|\gamma-\sigma|\le2r|J(\gamma)|$，与 (7)、(8) 矛盾。若有两个不同实根，它们只能是二次无理数。

### 3.4　第二次出现重根时

设 $J(D)=a(D-\sigma)^2$。则 $\sigma=-\tau/(2a)$，$2ar\sigma$ 为整数，且 $ar^3\sigma$ 也为整数，后者直接用 $r^3J$ 的有理根定理。写 $\eta=\gamma-\sigma$。由 (7) 得

$$
|\eta|\le 2^8 V\sqrt{MTz/|a|},\qquad |\sigma|\le 3V .
\tag{10}
$$

在 $\gamma$ 与 $\sigma$ 之间有 $|K'|\le2^9MTV$。若 $K(\sigma)=0$，则

$$
|a|\eta^2\le2^9MTV z|\eta|+2^{22} M V^3z^2,
$$

从而 $|\eta|\le2^{13}MTV^2z$，与 (8) 矛盾。故 $K(\sigma)\ne0$。由 $2ar\sigma\in\mathbb Z$ 及 (1) 各项的分母可知

$$
4a^2 r^4 K(\sigma)\in\mathbb Z\setminus\{0\}.
\tag{11}
$$

结合 (7)、(10) 得

$$
|a\eta^2/z+K(\sigma)|
\le2^{17}M^{3/2}T^{3/2}V^2\sqrt z+2^{22} M V^3z
<\tfrac12 |K(\sigma)|.
$$

最后一步将右端前两项乘以 $4a^2r^4$，利用 $rT\le\sqrt M$、$|a|\le M$ 和 $V$ 的定义，可用 $2^{26}M^9\sqrt z<1/2$ 控制。故 $aK(\sigma)<0$，并且

$$
\frac{|K(\sigma)|}{2|a|Q^3}
\le(\beta-\rho-\sigma/Q)^2
\le\frac{3|K(\sigma)|}{2|a|Q^3}.
\tag{12}
$$

这说明第二个重根之后，下一项在该根处不能再消失。定理一得证。

## 4　改写为两个纯幂的限制

### 4.1　有理重根

由 $q=Q+\beta/Q$ 直接得到

$$
rQ^2-(rq^2-2p)=-2r\delta-r\beta^2/Q^2,\qquad
rU-p\theta=r\theta\delta .
\tag{13}
$$

第一式右边的绝对值至多 $16M^{5/4}/\sqrt Q+4rT^2/Q^2<2^{-0.258b}$，小于 $1/2$。若 $R(\rho)\ne0$，由 (5) 及 $|R(\rho)|\ge r^{-3}$，有 $r|\delta|\ge(2|a|rQ)^{-1/2}$。式 (13) 的二次误差小于 $r|\delta|$，故距离大于 $2^{-0.314b}$。

若 $R(\rho)=0$，则 $r|\delta|\le32rV/Q\le32M^2/Q$，由 (13) 得

$$
\|rQ^2\|\le65M^2/Q<2^{-0.530b},\qquad
\|p\theta\|\le32M^2\theta/Q<2^{-0.115b}.
$$

### 4.2　实二次无理根

令 $P=aW^2+cW+e$ 不可约且具有实根。由 (4) 得 $|P(\beta)|<1$，从而 $|a|T_0\le3M$。选取 $\varepsilon$ 使 $2a\beta+c$ 与 $\varepsilon\sqrt\Delta$ 同号。因 $\Delta\ge1$，平方差分解给出

$$
|2a\beta+c-\varepsilon\sqrt\Delta|
\le4|aP(\beta)|
\le96 M^2 T_0^2/Q\le 2^{11} M^4/Q .
\tag{14}
$$

将第一条逼近式与整数 $aq^2+c$ 比较，误差至多为 (14) 的右端加 $|a|\beta^2/Q^2$。第二条与整数 $2aU$ 比较，误差至多为 (14) 的右端乘以 $\theta$。代入第 2 节的界即得 (2)。此处用到同一个 $\varepsilon$，独立选择两次符号会削弱判据。

## 5　相同指标的不同关系

以下只对原始的两条允许关系使用高度界。由它们消元形成的新多项式按真实升高后的高度估计。

### 5.1　不可约首项

先证明 $P\mid P_G$。若 $P_G\ne0$，由 (4) 得 $|P_G(\beta)|\le512 M^4/Q$。将 $P$ 与 $P_G$ 的 Sylvester 矩阵的常数列替换为在 $\beta$ 处求值的列。列运算不改变行列式，而该整数绝对值小于 1。故两式有公共因子。由 $P$ 不可约，$P\mid P_G$，即 $aP_G=a_GP$。

令 $D_*=aR_G-a_G R$。由 (4) 有 $|D_*(\beta)|\le2^{10}M^5/Q$，其次数至多三，系数至多 $2M^2$。同法再做一次结果式。具体地，两次矩阵的阶数都至多五。求值列中的幂次偏移至多为二，绝对值至多为 $2^{14}M^7/Q$。其余每列元素至多 $2M^2$。行列式绝对值至多为 $5!\,2^{14}M^7(2M^2)^4/Q<1$，故 $P\mid D_*$。非零常数情形已由求值界排除。

### 5.2　有理重根首项

由 (4)、$|\delta|\le32M^2\sqrt z$ 及 $r^2P_G(\rho)\in\mathbb Z$，可得 $P_G(\rho)=0$。若为单根，则它是最近的根，因为另一个根若存在，根间距至少为 $1/M$。前稿 [1] 第 3 节的有理单根引理对 $k=4$ 或 $5$ 均适用，后者利用 $rT\le\sqrt M$。故 $aP_G=a_G P$。

仍令 $D_*=aR_G-a_GR$。有 $|D_*(\beta)|\le128M^2T^3z$。又 $r^3D_*(\rho)$ 为整数，$|D_*'|\le40M^2T^2$，所以 $D_*(\rho)=0$。

若 $R(\rho)\ne0$，在 $\rho$ 处展开 $D_*$ 并用 (5)，有

$$
|D_*'(\rho)|\le128M^2T^3 z/|\delta|+32M^2 T|\delta|<1/r^2 .
$$

由于 $r^2D_*'(\rho)$ 为整数，导数消失。这给出 (3)。

### 5.3　第二次展开也必须一致

若 $R(\rho)=0$，则刚才得到的 $D_*(\rho)=0$ 给出 $R_G(\rho)=0$。以同一 $\gamma,V$ 代入另一关系，(7) 的两个界对 $J_G,K_G$ 仍成立，因为只需系数界和 $|\gamma|\le32V$。写

$$
mD+n_0=r^3(aJ_G-a_G J),\qquad m,n_0\in\mathbb Z .
$$

二次项已经抵消。各项系数给出 $|m|,|n_0|\le2^5 M^{7/2}$，并且

$$
|m\gamma+n_0|\le2^{17}r^3 M^2 T V^2z\le 2^{17} M^{13/2} z .
$$

若 $m\ne0$，令 $y=-n_0/m$，则 $m^2r^3J(y)$ 为整数。利用

$$
m^2[J(y)-J(\gamma)]=-(m\gamma+n_0)[a(m\gamma-n_0)+m\tau]
$$

及 (7)，该整数绝对值至多 $2^{42}M^{16}z<1$，故 $J(y)=0$。第 3 节已排除不同的有理根。若 $y$ 是重根，则 (11)、(12) 给出

$$
|\gamma-y|\ge\tfrac14 M^{-5/2}\sqrt z>2^{17}M^{13/2}z ,
$$

同样矛盾。因此 $m=0$，进而 $n_0=0$。得 $aJ_G=a_G J$，比较一次项也就得到 $D_*'(\rho)=0$。

若 $J$ 有重根 $\sigma$，用 (7) 消去两式的 $J$ 项，再用 (10) 将 $\gamma$ 换成 $\sigma$，有

$$
|aK_G(\sigma)-a_G K(\sigma)|
\le 2^{18}M^{5/2}T^{3/2}V^2\sqrt z+2^{23}M^2 V^3 z .
$$

左端乘以 $4a^2r^4$ 后为整数，右端乘以同一因子后至多 $2^{27}M^9\sqrt z<1$。故该整数为零。定理三得证。

## 6　第四权全部消失时的第五权

设 $k=5$ 且 $\beta\le\sqrt M/2$。前稿已排除高度至多 $\sqrt M$ 的最近有理单根。本节把这个根高限制去掉，保留对 $\beta$ 的上界。两者的区别在于，数值小的有理根仍可有很大的既约分母。

若 $P_5$ 为非零常数，(4) 直接矛盾。若为一次式或有两个不同有理根的二次式，取最近的 $\rho=p/r$，$r>0$，令 $T=\max(1,|\rho|)$、$D=P_5'(\rho)$，写 $a_2=[W^2]P_5$。由最近性和 (4) 得 $|\beta-\rho|\le2|P_5(\beta)|/|D|$。故 $\rho\ne0$，$T\le\sqrt M$，而有理根定理只保证 $rT\le M$。

这里使用 [1] 第 3 节在代入根高上界之前的恒等式和估计。具体地，取

$$
I_5=r^3\{AD\rho^2-U[qD\rho+P_6(\rho)]\}.
$$

这是非零整数。若其为零，则会有 $U\mid Drp^2$，但 $1\le|D|\le3M$，$U\ge\theta/(4M)>3M^4$。由 [1] 的式 (8)、(9)，

$$
|I_5|\le 2^{16}(\theta/Q)\,
r^3\left(\frac{|a_2|M^2T^7}{|D|^2}
+\frac{M^2T^6}{|D|}+MT^5\right).
$$

包括 $r^3$ 在内的括号可按三种情形控制。

- $a_2=0$ 时 $|D|\ge r$。后两项之和至多 $M^4T^4+M^4T^2\le2M^6$。
- $a_2\ne0$ 且 $|D|\ge |a_2|T/2$ 时，$|a_2|\ge r$。前两项之和至多 $6r^2 M^2T^5\le6M^4T^3$，末项至多 $M^4T^2$。
- 其余情况下 $|a_2|T^2\le2M$。当 $T>1$ 时，由常数项 $a_2\rho^2-D\rho$ 的界推出，$T=1$ 时显然成立。因 $r\le |a_2|$，有 $r^3T^6\le8M^3$。结合 $|D|\ge1$，三项之和至多 $32M^6$。

三种情况都给出 $0<|I_5|\le2^{21}M^6\theta/Q<1$。故一次式和分裂单根均不可能。再由 $4|a_2P_5(\beta)|<1$ 及整数判别式可知实根存在。常数项为零时只可能剩下零重根，而 $\beta^2/2>8M/Q$ 且此时 $|P_5(\beta)|\ge\beta^2$。若 $\beta\ge1$ 直接由 (4) 排除，若 $\beta<1$ 则 $T_0=1$ 同样排除。这证明定理四。

## 7　独立小分母检验示例

取 $b=30001$，只用 $A=2^{30000}, B=3^{30001}$，无须构造任何允许关系或判定对应的 $n$。对 $X/Y=Q^2$ 与 $\theta$ 分别做欧几里得算法，选取分母首次严格大于 $2^{1500}$ 的收敛分数 $h/k$，直接用整数验证

$$
(h,k)=1,\quad 2^{1500}<k<2^{1501},\quad |kX-hY|<Y2^{-1400}.
$$

| $X/Y$ | $k$ 的位数 | $h$ 的位数 | $Y$ 与 $\lvert kX-hY\rvert$ 的二进位数之差 |
| --- | ---: | ---: | ---: |
| $B^2/A^2$ | 1501 | 36601 | 1501 |
| $A^2/B$ | 1501 | 13951 | 1505 |

若存在 $1\le j\le\sqrt M<2^{406}$ 和整数 $m$ 使 $|jX/Y-m|<2^{-3400}$，则

$$
|km-jh|<2^{1501-3400}+2^{406-1400}<1 .
$$

于是 $k\mid j$，矛盾。这一证书同时排除了该指标在指定误差和分母范围内的所有命中。单用 $Q^2$ 一列已足够排除定理二中的有理重根条件。第二列用于独立核实倒数方向的检验。这个例子不排除实不可约的情形，也不能从一个指标外推到其他指标。

## 8　结论的边界

有理重根现在只允许三种局部情况。第一种和第三种必须在指定位置出现非零项，第二种必须转入实二次无理根。这里排除的是一再保持有理重根且下一项持续消失的机制，尚未排除上述三种情况本身。

式 (2) 保留了同一根号的符号，给出了一个独立于未知误差的后续问题。能否利用 $Q\theta=A$ 和 $A,B$ 的纯幂性质，证明两条逼近不能同时成立，仍未解决。即使解决，也需另行处理有理重根、第四权和第五权均消失、较大 $\beta$ 下的部分第五权情形以及本稿范围以外的高赋值指标。

## 参考与复算

1. 项目稿 Waring_Local_Branches_20261230.md，《华林取整问题中二次重根的限制与四阶消失》，尤其第 2–5 节。
2. Laurent Habsieger，[Explicit lower bounds for the distance of $(3/2)^k$ to the nearest integer](https://www.impan.pl/shop/en/publication/transaction/download/product/82203)，Acta Arithmetica 106 (2003)，第 300 页，定理 2。仅经前稿使用 $\beta$ 下界。
3. Waring_Repeated_Root_Check.py 使用 Python 标准库。核验 15 项余量、1000 组人工代数恒等式和第 7 节的两份整数证书。人工数据不承担存在性或一般性证明。
