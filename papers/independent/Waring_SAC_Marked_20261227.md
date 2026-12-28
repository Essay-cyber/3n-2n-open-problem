# 华林取整问题的带标记联合读取与二、三进混合模数

研究续稿　2026 年 12 月 27 日

## 摘要

本文沿交接稿的路线 A、B、C 构造一个有限模型。每一行保留指定的仿射平移、正误差区间和指数 $n$。同一行可以用整数的局部限制来算，也可以用一个给定导子的本原特征和来算。各行能否来自同一整数由一个两项复形的核判断。

对每个 $n\ge32$，得到三个结论。

1. 两个混合模数就能联合检出一个反例。每个模数在 $3^{n/2}$ 与 $6\cdot 3^{n/2}$ 之间。对于普遍适用于所有奇数标记、只取各行是否有短代表再作合取的模型，这个指数最优。
2. 另有一张行数随 $n$ 线性增长的表。原等式若失败，每行得分都是 $+1$。原等式若成立，至少一半行得分为 $0$ 或 $-1$。因此有一个保留单点的谱平均判据。
3. 在固定上取整、放宽分子的对照模型中，全部较早指标和其后一段指标的高精度取整值可能完全相同。第 7 节给出适用的精度和范围，说明这些读取不能替代真实平移。

本文给出有限尺度的等价判据与特定模型的下界。**尚未得到真实幂值所需的谱平均上界，原猜想仍未证明。** 以下整数论证明不依赖新发布的强 BSD 系列正确，也不宣称这些普通有限群已经实现为 SAC 的对象。

## 1　从 SAC 选取哪些步骤

根据交接稿 [A] 的建议，我核对了固定提交中的四卷 SAC 及三篇配套稿的相关论述。这里用到的是构造问题的思路。

| 原稿中的环节 | 在本题中落实的步骤 | 需要保留的边界 |
|---|---|---|
| SAC I，定义 51.1、定理 51.2 和 53.1 | 对同一输入组织多次读取，检查能否从输出恢复所求判断。第 4 节给出有限的反向计数 | 原文的熵不等式有独立输入、预测和恢复条件。本文的行彼此相关，不能当作独立输入 |
| SAC II，定理 7.13 | 保留具体限制箭头和带标记的核，见第 2 节 | 原文要求指定范畴中的有界复形映射和局部拟同构。这里不调用其乘积公式 |
| SAC III，推论 12.3 及证明 | 同一张表在所有行使用同一候选基。原文多项式模型允许同时消失的普通核维数至多为一，本题须区分维数零和一 | 原文归一化后该核长度为零。不能据此排除一个有限尺度整数 |
| SAC IV，定理 26.3 及第 27–29 节 | 对同一对象的全部局部坐标给出显式拼接条件 | 原文处理半阿贝尔簇的 Lie 坐标，整数短区间没有自动获得该下降定理 |

椭圆曲线配套稿的相对比较有几何同源和秩的假设。一般 BSD 配套稿的 Frobenius 抵消估计允许常数依赖于有限商上的类函数和测试函数。Artin 配套稿的正插值在指定零点匹配变换及导数。这些结论都没有直接给出第 5 节中导子和区间随 $n$ 变化的逐点估计。下文谱侧只用有限群特征正交性，未构造 Artin 零点能量。

## 2　保留具体平移的两项复形

### 2.1　容许常数误差的实数输入

令
$$
 H=3^n,\quad Q=2^n,\quad x=H/Q,\quad Y=\lceil x\rceil,\quad A_0=QY-H.
$$

因 $x$ 非整数，$\lfloor(H-1)/(Q-1)\rfloor=\lfloor x\rfloor$ 失败当且仅当 $A_0\le Y-1$，即 $0<A_0<x$。令
$$
 \mathcal A=\{a\in\mathbb Z:0<a<x,\ a\text{ 为奇数}\}.
$$

允许取任何整数 $y$ 使 $|y-x|\le 3/4$。例如先以绝对误差至多 $1/4$ 估计 $x$，再取最近整数。定义有符号标记
$$
 B=Qy-H,\qquad |B|\le 3Q/4.
$$
因为 $x/Q=(3/4)^n<1/4$，若失败，则 $Y-x<x/Q$，其他整数到 $x$ 的距离均大于 $3/4$，所以 $y=Y$。反之 $0<B<x$ 强制 $y=Y$。于是
$$
 \boxed{\,\text{原等式失败}\iff B\in\mathcal A.\,}                     \tag{1}
$$

正区间与符号都不可省略。采用粗近似的目的在于构造表时无需事先判明 $x$ 落在最近整数的哪一侧。没有声称取得这种绝对精度的成本很低。

### 2.2　每行读取什么

第 $i$ 行选 $2\le s_i\le n,\ 0\le j_i\le n$，令 $M_i=2^{s_i}3^{j_i}>2x$。局部允许集合为
$$
 S_i=\{a\in\mathcal A:a\equiv -3^n\bmod 2^{s_i},\
                          a\equiv Qy\bmod 3^{j_i}\}.
$$
等价于 $a\equiv B\bmod M_i$。每行至多一个候选，令 $P_i=\#S_i$。这里的三进读取只需要 $y\bmod 3^{j_i}$，二进读取只需要指数 $n$ 和模数 $2^{s_i}$。若 $J=\max j_i$，可先取 $u=3^{n-J}\bmod Q$，对 $3^Ju/Q$ 精确到 $1/4$ 后取最近整数，即得到一种容许的 $y\bmod 3^J$。这是由 $x-3^Ju/Q$ 为 $3^J$ 的整数倍得到的。这个实现仍可涉及 $Q$。

令 $V=\mathbb Z[\mathcal A]$ 为以候选作基的自由阿贝尔群，$V_i=\mathbb Z[S_i]\subset V$。取集中在 0、1 次的复形
$$
 \bigoplus_{i=1}^k V_i
 \xrightarrow{\ \partial\ } V^{k-1},\qquad
 (v_1,\ldots,v_k)\longmapsto (v_{i+1}-v_i)_{1\le i<k}.
$$
它的 $H^0$ 是 $\mathbb Z[\bigcap_i S_i]$，$H^1$ 是余核。标记随每个 $S_i$ 进入复形。若所有 $V_i$ 都是一维，但两行对应不同基向量，核仍为零。例如 $x=12,B=37,M_1=32,M_2=36$ 时两行分别给出 5 和 1。这个例子只说明局部读取的区别。

**拼接引理。** 若
$$
 \gcd(M_i,M_{i+1})\ge x\quad (1\le i<k),\qquad
 \operatorname{lcm}(M_1,\ldots,M_k)\ge Q,                              \tag{2}
$$
则
$$
 \boxed{\ \operatorname{rank}_{\mathbb Z} H^0
       =\prod_{i=1}^k P_i=\mathbf 1_{\{B\in\mathcal A\}}.\ }            \tag{3}
$$

证明。若全行非空，相邻候选之差被公共模数整除且绝对值小于 $x$，所以相等。共同候选 $a$ 满足 $B-a$ 被总最小公倍数整除，而 $|B-a|<3Q/4+x<Q$。故 $B=a$。反向直接取 $a=B$。同一证明适用于任何连通的重叠图。只保留格指数会丢失 $S_i$ 的位置。例如对照标记 $1$ 和 $Q-1\equiv-1\bmod Q$ 应分别在有符号区间取 $1,-1$，结论分别为 1 和 0。

## 3　按行数压低局部模数

设
$$
 J=\lfloor\log_3 x\rfloor,\quad R=(Q/x)^{1/k},\qquad
 1\le k\le\lfloor\log_2(Q/x)\rfloor .
$$
对 $1\le i\le k$ 取
$$
 j_i=J-\lfloor(k-i)\log_3 R\rfloor,\qquad
 s_i=\left\lceil\log_2\frac{Q}{3^J R^{i-1}}\right\rceil .                \tag{4}
$$
有 $j_i$ 不减、$s_i$ 不增。由 $x>Q/x$ 得 $j_i\ge0$。由 $3^J<x$ 和 $R\ge2$ 得 $s_k\ge2$，并且 $s_1\le n$。直接取整给出
$$
 \frac{3^J}{R^{k-i}}\le3^{j_i}<\frac{3\cdot3^J}{R^{k-i}},\qquad
 \frac{Q}{3^JR^{i-1}}\le2^{s_i}<\frac{2Q}{3^JR^{i-1}} .
$$
因此
$$
  xR\le M_i<6xR,\qquad
  \gcd(M_i,M_{i+1})=2^{s_{i+1}}3^{j_i}\ge x,\qquad
  \operatorname{lcm}_i M_i=2^{s_1}3^J\ge Q.                            \tag{5}
$$
实际 $M_i>2x$，因为 $x$ 非整数且 $2x$ 也不是整数。由 (3)，每个指标的失败判定都可拆成这 $k$ 个局部存在性判定。

**两行特例。** 此时 $xR=\sqrt{xQ}=3^{n/2}$。忽略取整引起的 $O(1)$ 后，各指数如下。

| 行 | $s_i/n$ 的极限 | $j_i/n$ 的极限 |
|---|---:|---:|
| 1 | 0.41503750 | 0.23814049 |
| 2 | 0.20751875 | 0.36907025 |

新旧条件指向同一个特定 $B$。例如 $n=32$ 时 $x\approx431439.8833$，两行为 $(15,7),(8,11)$，模数是 $71663616,45349632$，最大公因数 $559872$，最小公倍数 $5804752896$。取最近整数 $y=431440$，真实标记 $501334399$ 在两行都不命中。对照标记 $45349633$ 只命中第二行，$71663617$ 只命中第一行，$1$ 在两行都命中。

这里压低的是局部模数。两行总共仍使用足够大的最小公倍数，既没有把全部计算量降到上述规模，也没有降低原问题中的距离底数。

## 4　为什么两行的指数不能再降

**模型范围。** 固定 $n$ 后，对所有奇数 $1\le B<Q$ 判别 $B<x$。每行只观察 $B\bmod M_i$，其中 $M_i$ 为正偶数。只有所有行都通过时才接受。每一行都必须放行每一个真标记。行可以使用任意这样的放行规则。这里使用完整的正代表范围，(2) 对这个范围也成立，因为 $0<B<Q$ 时 $|B-a|<Q$。

**定理。** 在这个模型中，若联合判定无误，则
$$
 \prod_{i=1}^k\left\lceil\frac{4M_i}{x}\right\rceil
 >\frac{Q}{4x},\qquad
 \sum_{i=1}^k\log\max(1,M_i/x)>
 \log(Q/x)-\log4-k\log5.                                             \tag{6}
$$
此处 $\log$ 表示自然对数。对固定 $k$ 且 $n$ 充分大，必有
$$
             \max_i M_i>\frac{x(Q/x)^{1/k}}{5\cdot4^{1/k}}.
$$

证明。取距 $x/2$ 不超过 1 的奇数 $c$，考虑 $v_h=2Yh$，其中整数 $h\ge0$ 满足 $v_h\le Q-1-c$。这些数的个数大于 $(Q-1-c)/(2Y)>Q/(4x)$，后一式由 $n\ge32$、$Y<x+1$ 和 $x/Q<1/4$ 直接得到。每行把 $[0,M_i)$ 按长度 $x/4$ 切成半开区间，末段可较短。记录 $v_h\bmod M_i$ 所在段。

若两条记录相同，取较大与较小的 $v_h$ 之差 $v$。在每一行中，$v$ 都同余于某个绝对值小于 $x/4$ 的偶数 $e_i$。那么 $B=c+v$ 满足 $x<B<Q$，但第 $i$ 行必须放行它，因为它与真标记 $c+e_i\in\mathcal A$ 同余。这与无误判矛盾。故所有段记录互异，得到第一式。再用 $\lceil4u\rceil\le5\max(1,u)$ 即得第二式。

因此 (5) 对固定行数给出了最优的指数。若进一步限制 $M_i=2^{s_i}3^{j_i}$、$j_i\le J$，则最大二进深度还必须达到
$$
             \max_i s_i\ge\lceil\log_2(Q/3^J)\rceil .
$$
否则所有模数的最小公倍数 $D<Q$。若 $D\ge x$，标记 $1+D<Q$ 会和 1 完全相同，因为 $D$ 是偶数。若 $D<x$，取第一个达到 $x$ 的 $1+hD$，它小于 $2x<Q$，仍会误判。(4) 恰达到这个深度。

这两个下界都要求对所有奇数标记正确。它们没有限制只对 $B=2^ny-3^n$ 使用特殊幂关系的证明，也没有限制允许各行互传候选值的算法。

## 5　谱侧的第二种读取与一致间隔

### 5.1　只用本原特征，保留符号

对一行 $(s,j)$ 置 $q=2^s$，$M=q3^j>2x$，定义实区间
$$
 I_j(y)=\left(\frac{Qy-x}{3^j},\frac{Qy}{3^j}\right).
$$
定义归一化特征和，星号表示导子恰为 $q$ 的 Dirichlet 特征，偶数处的值按零处理。
$$
 T_{s,j}(y)=
 \frac{2}{\varphi(q)}
 \sum_{\chi\bmod q}^{*}\overline{\chi(3)^{\,n-j}}
 \sum_{z\in I_j(y)\cap\mathbb Z}\chi(z).                              \tag{7}
$$

**精确公式。** 以 $[u]_M$ 表示 $[0,M)$ 内的代表，则
$$
 T_{s,j}(y)=
 \mathbf 1_{\{0<[B]_M<x\}}-
 \mathbf 1_{\{0<[B+M/2]_M<x\}}\in\{-1,0,1\}.                         \tag{8}
$$
特别地 $P_i=1$ 当且仅当 $T_{s_i,j_i}=1$。

证明。对奇数 $u$，把模 $q$ 的全部特征减掉由模 $q/2$ 提升的特征。归一化后得到
$$
 \frac2{\varphi(q)}\sum_{\chi\bmod q}^{*}\overline{\chi(u)}\chi(z)
 =\mathbf 1_{\{z\equiv u\bmod q\}}
  -\mathbf 1_{\{z\equiv u+q/2\bmod q\}} .
$$
这对 $q=4$ 也成立。取 $u=3^{n-j}$。由 $a=Qy-3^jz$，两个类依次给出 $a\equiv B,B+M/2\bmod M$。因 $|I_j|=x/3^j<q/2$，两类至多一类有一个代表。于是得到 (8)。

这一步把交接稿的全特征计数变成了多行带符号的本原特征表达式。它和 (3) 是同一有限问题的两种精确计算。**正交性本身没有产生抵消估计。**

### 5.2　让每个非反例至少有一半行提供排除信号

置
$$
 L=\lceil\log_3(Q/x)\rceil,\qquad 1\le d\le L,\qquad
 j=J-L,\ldots,J,\qquad s(j)=\left\lceil\log_2(x3^d/3^j)\right\rceil .
$$
共有 $L+1$ 行。$J-L\ge2$ 对 $n\ge32$ 成立，因为 $\log_3(3/2)>11/30$，从而 $J-L>n/10-2$。又 $3^L<3Q/x$，故 $2\le s(j)\le n$。写 $M_j=2^{s(j)}3^j$，有
$$
                      x3^d\le M_j<2x3^d .                           \tag{9}
$$

**间隔定理。** 原等式失败时所有 $T_{s(j),j}=1$。原等式成立时，至少 $d$ 行满足 $T_{s(j),j}\le0$。

证明。若至多 $d-1$ 行没有命中，按 $j$ 排序的相邻命中行相距至多 $d$。对 $j<j'$，其公共模数为 $M_{j'}/3^{j'-j}$，所以相邻命中行的公共模数至少为 $x$。全部命中行指向同一 $a$。首末命中行的跨度至少为 $L-d+1$，两行的最小公倍数至少为
$$
                   x3^d\,3^{L-d+1}=x3^{L+1}\ge Q .
$$
由 (2) 的证明得到 $B=a$，即原等式失败。反向由 (1) 与 (8) 得到。

取 $d=\lceil(L+1)/2\rceil$，定义
$$
                    \mathcal T_n=\frac1{L+1}
                       \sum_{j=J-L}^J T_{s(j),j}(y).
$$
则对每个容许的 $y$，
$$
 \boxed{\quad
 \begin{aligned}
 \text{原等式失败}&\ \Longrightarrow\ \mathcal T_n=1,\\
 \text{原等式成立}&\ \Longrightarrow\ \mathcal T_n\le 1/2 .
 \end{aligned}\quad}                                                \tag{10}
$$
此时 $L=(\log_3(4/3))n+O(1)$，每行混合模数在 $3^{n/2}$ 和 $2\cdot3^{3/2}3^{n/2}$ 之间。只用两行也有半数间隔。长表的作用是允许寻找关于 $j$ 的联合估计，且容许部分行缺失。若要用平滑权重，应重新计算遗漏行的权重。

**错行数的界接近最优。** 对任意 $1\le d\le L-2$，取前 $L-d-1$ 行的最小公倍数 $D$，则
$$
             D=M_{J-L}3^{L-d-2}<2x3^{L-2}<2Q/3 .
$$
普通奇数标记 $B=1+D$ 大于 $x$ 而小于 $3Q/4$。它在这些行都与 1 同余，故至多有 $d+2$ 行没有命中。这只说明一般标记模型中不能把错行数普遍增大很多，没有构造真实幂值的反例。

### 5.3　为什么平均能量还不够

只在这一段固定 $I=I_j(y)$，让相位里的 $u$ 遍历模 $q$ 的单位，记对应的得分为 $T(u)$。若 $I$ 含有 $m$ 个奇整数，由上面的正交公式，
$$
          \frac1{\varphi(q)}\sum_u T(u)=0,\qquad
          \frac1{\varphi(q)}\sum_u |T(u)|^2=\frac{2m}{\varphi(q)} .      \tag{11}
$$
因为正、负支集各有 $m$ 个元素且不相交。只要 $m>0$，仍有某个位置恰取 $+1$，故逐特征取绝对值之和的相应归一化上界至少为 1。把 (11) 套给指定的 $u_j=3^{n-j}$ 或假定各行相互独立，都没有依据。

多行间隔给出了一个具体的目标。例如只要从独立估计证明某范围内 (7) 沿上述表的平均不超过 $3/4$，就能排除该范围的孤立反例。由于 (10)，这个目标在逻辑上仍和原排除问题等价。下文讨论能否从较早与较晚指标免费获得这部分信息。

## 6　后移表实际能分开多少个误差

回到 $Y=\lceil x\rceil$。固定 $C=QY$。对 $0<a<x$ 放宽真实分子为 $X_a=C-a$。对 $m=n+t\ge1$ 定义
$$
 z_m(a)=(3/2)^t(Y-a/Q),\qquad F_t(a)=\lceil z_{n+t}(a)\rceil .
$$
当 $a=A_0$ 时恢复真实幂值。放宽后仅保留同一缩放递推，不要求 $X_a=3^n$。如果 $a$ 改变，(1) 中的真实平移要求通常已被破坏。

**跳点引理。** 对 $t>0$，$F_t$ 在 $(0,x)$ 中的跳点都是
$$
             b_{t,l}=C-\frac{2^{n+t}}{3^t}l,\qquad l\in\mathbb Z .      \tag{12}
$$
从左向右经过跳点时值减少 1，跳点本身取右侧值。若指定了一段 $t$，则整张表的分段由全部不同的跳点给出。每段的输出向量都不同，因为各行不增且至少一行严格下降。

每个正跳点满足 $3^t b_{t,l}=2^n(3^tY-2^tl)\ge2^n$，所以
$$
             t/n>\log_3(4/3)>0.26184.
$$
若两个不同位置的跳点来自 $s\le t$，则
$$
       |b_{s,h}-b_{t,l}|\ge 2^{n+s}/3^t ,                            \tag{13}
$$
因为乘 $3^t$ 后为 $2^{n+s}$ 的非零整数倍。两处位置相同只计一次。

取任一长度不超过 $e^{un}$ 的区间，把其中不同跳点各选一行代表，按行号排序。相邻的行号比例 $v=s/n,\ v'=t/n$ 因 (13) 满足
$$
       v'\ge (\log_3 2)(1+v)-u/\ln 3
           >0.63092(1+v)-u/1.0986 .
$$
从 $0.26184$ 迭代，得到下表。表中只对 $(0,x)$ 内计数。

| 区间长度上限 | 同时读取的行 | 不同跳点至多 | 不同输出向量至多 |
|---|---:|---:|---:|
| $e^{0.394n}$ | $1\le t\le0.43n$ | 1 | 2 |
| $e^{0.394n}$ | $1\le t\le0.71n$ | 7 | 8 |
| $e^{0.380n}$ | $1\le t\le0.77n$ | 12 | 13 |

例如第三行，第 13 个不同跳点若存在，其行号除以 $n$ 会大于 $0.77022$。表中的数字控制最坏情况下的整张表，不依赖概率分布。将 $F_t$ 再模任意 $3^k$、读取其逆元（若存在）或测试它和小乘数的同余，都不会增加输出种数。这个论证不包括直接读取 $z_m(a)$ 的无限精度实数值。

输出种数少本身还不足以控制真实标记所在的那一段。它可能很短。下面直接讨论该段。

## 7　保留真实点的条件性推论

### 7.1　更早指标和前四分之一个指标长度

假设 $n$ 失败。对任意 $0<a<x$ 同时有
$$
 \begin{aligned}
 \lceil 2^b z_m(a)\rceil &=\lceil 2^b(3/2)^m\rceil
   &&(1\le m<n,\quad 0\le b\le\min(m-1,\lfloor0.04n\rfloor)),\\
 \lceil 2^b z_{n+t}(a)\rceil &=\lceil 2^b(3/2)^{n+t}\rceil
   &&(0\le t\le n/4,\quad 0\le b\le\lfloor0.41n-0.59t\rfloor).
 \end{aligned}                                                       \tag{14}
$$
所有指标和精度均为整数。这里保留的是向上取整的值。

证明。过去一行令 $r=n-m$。若 $3^r>x$，则相对真实值的改动小于 $2^{b-m}$，而真实值 $2^b(3/2)^m$ 到最近整数至少为 $2^{b-m}$，用到了 $b<m$。若 $3^r\le x$，则 $r<0.37n$。从 $2^{b+r}Y/3^r$ 向下的改动是 $2^{b+r}a/(Q3^r)<1/3^r$，因为 $\log_2(3/2)<0.59$。该中心值若为整数，向下微调仍不改变上取整，否则它距下方整数至少为 $1/3^r$。

未来一行从 $2^{b-t}3^tY$ 向下改动 $2^{b-t}3^ta/Q$。当 $b\le t$ 时，$3^t x/Q<1$，改动小于 $2^{b-t}$。当 $b>t$ 时中心为整数，改动小于 $2^b(3/2)^t(3/4)^n<1$。两种情形均不改变上取整，代入真实的 $A_0$ 即得 (14)。

### 7.2　同一实际窗口里能否复制整张表

**本小节另用两条项目旧结果 [C]、[D]，不作为前五节的前提。** 设 $n\ge2^{31}+100$ 是最小反例。令 $P$ 为两个窗口里整除 $A_0+3^{n-2i}$ 的素数之积，$i=1,2$ 分别对应 $(0.326n,0.648n]$ 和 $(0.218n,0.315n]$。F121 第 1 节的式 (1) 给出
$$
               A_0>4P(1.16140030)^n .
$$
对照点沿用 [C] 第 3、6 节的条件。它是奇整数 $0<a<x$，$\gcd(a,Y)=1$，$v_3(C-a)=j_*=\lceil n/8\rceil$。在两个窗口逐素数检查 $a+H/9^i$ 和 $a+(C-a)/9^i$，要求二者的整除与未整除记录均复制真实点。也可以加上 [C] 式 (8) 的赋值要求。因为 $v_3(H)=n$，这些对照点都不等于 $A_0$。

置
$$
                   U=A_0 e^{-0.0115n}.
$$
对任一包含于 $(0,x)$ 的长 $U$ 开区间，[C] 定理 2 的参数满足
$$
 \begin{aligned}
 G&=\ln U-j_*\ln3-\ln P\\
  &>n\big(\ln(1.16140030)-0.0115-(\ln3)/8\big)+\ln(4/3)\\
  &>0.00079n>1600(\ln n)^2 .
 \end{aligned}
$$
故该区间中有超过 $e^{0.0007n}$ 个对照点。这里使用 [C] 的下界 $(1-n^{-10})e^G n^{-5}/3$。另外 $2U<e^{0.394n}$。选取与 $A_0$ 成比例的 $U$，保证即使 $A_0$ 很靠近零，其左侧也始终有足够长的可用区间。

**第一种检验。** 若 $x-A_0\ge U$，则在 $(A_0-U,A_0+U)$ 中，$1\le t\le0.43n$ 的整张表至多一个不同跳点。真实点不会是跳点，因为 $(3/2)^{n+t}$ 非整数。故左右至少有一侧长 $U$ 的开区间完全复制真实表。由 (14) 和上述计数，有超过 $e^{0.0007n}$ 个对照点同时复制两组窗口、(14) 的全部精度读数和直至 $1.43n$ 的全部上取整。

**第二种检验。** 对任何正整数 $T$，若不足上述数量的对照点能同时复制 (14) 和 $1\le t\le T$ 的整张上取整表，那么 $(A_0-U,A_0)$ 内必有一个跳点。否则这个左侧区间就足够。由 (12)，相应 $t$ 必满足
$$
 \boxed{\quad 0.26184n<t\le T,\qquad
 0<\delta_{n+t}<e^{-0.0115n}(3/2)^t\delta_n,\quad
 \delta_m=\lceil(3/2)^m\rceil-(3/2)^m .\quad}                        \tag{15}
$$
确切地，跳点处的整数 $l$ 比真实幂值大 $(3/2)^t(A_0-b_{t,l})/Q$，而上取整至多为 $l$。这一侧的选取给出了所需的方向。

当 $T=\lfloor0.71n\rfloor$，(15) 右端小于 $e^{-0.0113n}$。当 $T=\lfloor0.77n\rfloor$ 且 $A_0\le e^{0.3915n}$，有 $U\le e^{0.380n}$，于是右端小于 $e^{-0.00093n}$。当 $T=\lfloor0.43n\rfloor$，若对照点不足，还必须有 $x-A_0<U$。这些额外的接近整数条件仍远弱于断言 $n+t$ 也失败。

所以，前稿 [B] 针对 $Y_m$ 的后移分离条件在一定范围内可被大量对照点同时复制。它针对实数 $x_m$ 的部分不自动包含在这里。即使对照点存在，它们也未通过 $X_a=3^n$ 这个精确条件，不构成反例。

## 8　可检验的下一步

最值得单独研究的是 (7) 中的联合相位。相邻行有 $3u_{j+1}=u_j$ 和 $I_{j+1}(y)=I_j(y)/3$，而二进导子每一步缩小两倍或四倍。一个具体目标是对同一 $y$ 保留这些关系，控制沿整段 $j$ 的有符号和。对每个特征分别求绝对值会丢掉要用的符号。

若考虑更宽的一族相位，先用第 5.2 节的普通标记检验适用范围。一个对所有标记统一声称平均严格小于 1 的论证，必被 $B=1$ 否定。可行的进一步估计必须使用 $3^{n-j}$ 与实区间端点的共同来源。现有证明只在局部与全局之间搬运这个条件，尚未把它转化为独立的上界。

## 9　核验及原文

配套程序 `Waring_SAC_Marked_Check.py` 只需 Python 标准库。小导子的本原特征用形式单位根精确计算，指数取整通过整数幂比较完成，常数用有理数夹逼。运行结果如下。

| 检验内容 | 数量 |
|---|---:|
| 本原特征和与正负剩余类公式 | 5,060 |
| 参数族及其中的接近错行下界样例 | 1,298 族、472 例 |
| 小尺度有符号标记，包含合成命中 | 48,384 个，其中 599 个命中 |
| 原区间与混合模数的直接比较 | 4,035 |
| 过去和未来的精度分支 | 9,761 |
| 小尺度跳点的左右取值 | 66 |

小规模遍历包括人为标记，不能作为真实反例的证据。程序未重复旧稿的大规模扫描，也未重新认证 F121 的积分证书或 [C] 的筛法。本文是研究稿，尚待独立审阅。

### 项目依据

- [A] [《合成算术上同调（SAC）的方法论及其对华林取整问题的适用性》](Waring_SAC_Methodology_20261227.md)，2026-12-27，第 4–6 节。
- [B] 《华林取整问题中三进同余的跨层关系与后移指标的分离》，2026-12-27，第 5、6 节。
- [C] 《华林取整问题中大素因子的赋值与两个窗口的精确计数》，2026-12-27，第 3 节定理 2 和第 6.1 节。
- [D] [项目 F121 v37，整数误差的素因子与前驱网格的分母](https://github.com/Essay-cyber/3n-2n-open-problem/blob/0254469dfe2a25a6e99373df4a88d0c36ba1172c/papers/F121/ATG_F121_v37.md)，第 1 节式 (1)。

### OpenAI 研究系列

[仓库发布记录](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md#december-25-2026) 将下列预印本列在 family 387。链接固定到交接稿所用提交。以下为针对性阅读位置，未对整套预印本逐页审计。

1. [Synthetic arithmetic cohomology I. Construction and Riemann–Roch](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/paper.pdf)，[LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex)，第 14、51、53 节。
2. [Synthetic arithmetic cohomology II. Comparison to Galois cohomology](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/paper.pdf)，[LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/build/main.tex)，第 1、7、52 节，特别是带缺陷的乘积公式。
3. [Synthetic arithmetic cohomology III. Periods, heights and regulators](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-III-Periods-heights-and-regulators-December-25-2026/paper.pdf)，[LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-III-Periods-heights-and-regulators-December-25-2026/build/main.tex)，第 12 节，特别是表格读取推论及其证明。
4. [Synthetic arithmetic cohomology IV. L-functions of abelian varieties](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-IV-L-functions-of-abelian-varieties-December-25-2026/paper.pdf)，[LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-IV-L-functions-of-abelian-varieties-December-25-2026/build/main.tex)，第 26–29 节的坐标下降。
5. [Artin holomorphy and positive interpolation](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/paper.pdf)，[LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex)，第 1 节的半直线正插值。
6. [The strong Birch and Swinnerton-Dyer conjecture for elliptic curves over ℚ](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-strong-Birch-and-Swinnerton-Dyer-conjecture-for-elliptic-curves-over-Q-December-25-2026/paper.pdf)，[LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-strong-Birch-and-Swinnerton-Dyer-conjecture-for-elliptic-curves-over-Q-December-25-2026/build/main.tex)，第 1 节的商比较。
7. [The Birch and Swinnerton-Dyer conjecture for abelian varieties over number fields](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/paper.pdf)，[LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex)，第 1 节的 Frobenius 抵消定理。
