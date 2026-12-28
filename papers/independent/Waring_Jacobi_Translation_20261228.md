# 华林取整问题的平移、平方判别与短区间二次特征和

研究续稿　2026 年 12 月 28 日　待独立审阅

## 摘要

前稿 [1] 把未决的次数下界集中到一条等差数列。第 1 节说明，同一步长的窗口平移时，末端自接触项不变，次数变化只记录两个端点。随后改用整数方法，保留短区间的顺序，加入一项三进整除条件。

给定指数 $n$ 和 $Y=\lceil(3/2)^n\rceil$，第 2 节构造一条步长为 8 的等差数列 $\mathcal Z$，项数至多 $(9/8)^n$。取整等式失败当且仅当它包含一个完全平方。对数列中的每个 $z$ 以连续的模数 $6j+1$ 计算 Jacobi 符号，再作混合矩。将乘积的平方自由部分较小的项全部删除后，仍有以下结论。表内长度均向上取到 2 的整数次幂。

| 版本 | 指标范围 | 每段长度 | 段数 | 保留的乘积平方自由部分 | 混合和与失败指示函数之差的绝对值 |
|---|---:|---:|---:|---:|---:|
| 有限 Fourier 求和 | $n\ge4096$ | $2^{0.70n}$ | 2 | $>2^n$ | $<e^{-0.01n}$ |
| 显式 Burgess 界 | $n\ge2^{31}$ | $2^{0.54n}$ | 12 | $>9^n$ | $<e^{-0.01n}$ |

这里的平移参数可以独立选取，精确定义见第 3 节。第一行不调用 Burgess 界。两行都不依赖 SAC 的基础定理。第二行引用 [3] 的显式常数。

**第 6、7 节的结果。** 若只保留模数平方自由且彼此互素的配对，仍可保留半数以上的配对，并得到误差小于 $e^{-0.02n}$ 的判据。固定 $n$，再让中心从 $Y$ 移至 $Y+t$，$|t|\le\lfloor s^{1/3}/4\rfloor$，其中 $s$ 是小于 $(3/2)^n$ 的最大 3 的幂。在这个范围内，大值位置至多组成两段同公差的有限等差数列，占比小于 $e^{-0.075n}$。这是关于移动中心的结果，不能用这一比例给真实中心赋予概率。

**尚缺的估计。** 证明任一保留和在一个允许的位置小于 $1/2$，足以排除相应指标。本文给出的是它到 0 或 1 的距离控制，未证明它总在 0 这一侧。特征和中若出现平方，其贡献恰好为 1，不能对这一项使用非主特征的消去估计。

## 1　沿前稿的等差数列平移

设 $n\ge7$，记

$$
 Q=2^n,\qquad H=3^n,\qquad X=H/Q,\qquad Y=\lceil X\rceil,\qquad A=QY-H .
$$

原取整等式及其失败指示函数为

$$
 \left\lfloor\frac{H-1}{Q-1}\right\rfloor=\lfloor X\rfloor,\qquad
 I_n=\mathbf1_{\{0<A<X\}} .
 \tag{1}
$$

这是因为 $(H-1)/(Q-1)>X$，左端超过 $\lfloor X\rfloor$ 当且仅当 $A\le Y-1$。真实标签为 $A=[-H]_Q$，其中 $[\,\cdot\,]_Q$ 为最小非负代表。

仅本节沿用 [1] 的 SAC I 系统、剖面和归一化。对任意奇数标签集 $D$，该文式 (2) 给出

$$
 d(B_D(A))=e(D)-\mathbf1_{\{A\in D\}} .
$$

记 $g=Q/2$，$N=g\varphi(H^2-4)$，$b=\log3$，$c=3/5$。由 [1] 第 6 节中对**任意两个不同末端标签**的交重数计算，以及不交剖面的次数加法公式，

$$
 e(D)=|D|e_1-\frac{cH\log2}{Nb^2g}
       \sum_{\{u,v\}\subseteq D,\ u\ne v}\gcd(u-v,Q).
 \tag{2}
$$

这里每个无序对只计一次。单标签次数 $e_1$ 相同，因为群平移只改变各个特征的 Fourier 系数的相位。逐个加入标签时，接触对先前标签的和是线性的，故没有三重修正项。

取 $h=2^k$，$a=[-H]_h$。把 $u_j=[a+jh]_Q$ 视为周期 $Q/h$ 的序列。对固定 $0<L<Q/h$，令 $D_t=\{u_t,\ldots,u_{t+L-1}\}$。由于所有差的最大公因数在平移下不变，(2) 给出

$$
 d(B_{D_{t+1}}(A))-d(B_{D_t}(A))
 =\mathbf1_{\{A=u_t\}}-\mathbf1_{\{A=u_{t+L}\}} .
 \tag{3}
$$

因此除了真实标签进出窗口的两个位置，全部相邻差都为零。相邻差的绝对值在一个周期内的和恰为 2。只控制平均变化量没有给出跳跃的起点。以下各节另行建立不依赖 (2) 的算术判据。

## 2　缩到一条步长为 8 的数列

定义整数

$$
 m=\lfloor\log_3(Y-1)\rfloor,\qquad s=3^m,\qquad
 R=3^{n-2m},\qquad
 \mathcal Z=\left\{z\in\mathbb Z:
      \frac{(Q-1)Y}{R}<z<\frac{QY}{R},\quad z\equiv1\pmod8\right\}.
 \tag{4}
$$

因为 $X$ 不是整数，$s\le Y-1<X<3s$，故 $m=\lfloor\log_3 X\rfloor$。又 $2m<n$，$H=Rs^2$。式 (4) 只用 $n,Y$ 就能列出两个端点和剩余类。$m$ 可以用整幂比较求出。

**引理 1。** 对 $n\ge7$，

$$
 \mathcal Z\subset (s^2-s,s^2+s),\qquad
 |\mathcal Z|\le(9/8)^n,\qquad
 I_n=\#\{z\in\mathcal Z:z\text{ 是完全平方}\}.
 \tag{5}
$$

**证明。** $z$ 与整数 $u=QY-Rz$ 一一对应，窗口要求 $0<u<Y$，即 $1\le u\le Y-1$。而

$$
 z-s^2=(A-u)/R,\qquad Q/R=s^2/X<s .
$$

因 $0<A<Q$ 且 $0<u<Q$，故 $|z-s^2|<s$，此区间内唯一可能的平方为 $s^2$。它是奇数平方，自动满足模 8 条件，并且恰好对应 $u=A$。最后

$$
 |\mathcal Z|\le1+\frac{Y}{8R}
 <1+\frac{(9/8)^n+1}{8}\le (9/8)^n,
$$

其中 $R=H/s^2>H/X^2=(4/3)^n$。证毕。

与前稿对接时，$u$ 需满足 $u\equiv QY\bmod R$ 以及 $u\equiv-H\bmod8$。若还保留前稿更深的 $k\ge3$ 位，只须将 $z\equiv1\bmod8$ 改为 $z\equiv s^2\bmod2^k$，后面所有误差上界仍成立。取 8 的好处是其剩余类固定。

**范围说明。** 这个平方判别本身可以直接用整数平方根完成。重写的用途在于接下来能够对不同模数的联合平均作统一估计，不能据此宣称提高了单个指标的计算效率。

## 3　平移后的 Jacobi 符号与保留和

记 $\left(\frac{z}{v}\right)$ 为正奇数分母的 Jacobi 符号，不互素时取零。取正整数 $L$、平移 $t\ge0$，令

$$
 J_t=\{t+1,\ldots,t+L\},\quad v_j=6j+1,\quad
 C_t(z)=\frac1L\sum_{j\in J_t}\left(\frac{z}{v_j}\right).
 \tag{6}
$$

若 $z=s^2$，则对每个 $j$ 都有 $\left(\frac{z}{v_j}\right)=1$，因为 $s$ 只有素因子 3。于是 $C_t(s^2)=1$。对其余标签，第 4 节将给出一致的消去估计。

取 $p$ 个平移 $0\le t_i\le L$，可以相同。对元组 $\mathbf j\in\prod_i J_{t_i}$ 写 $P(\mathbf j)=\prod_i v_{j_i}$。记 $\operatorname{sf}(P)$ 为唯一使 $P/\operatorname{sf}(P)$ 成为整数平方的平方自由正整数，即只保留奇数次幂的素因子。定义

$$
 \begin{aligned}
 \mathcal M_p(\mathbf t)
 &=\sum_{z\in\mathcal Z}\prod_{i=1}^p C_{t_i}(z)\\
 &=\frac1{L^p}\sum_{\mathbf j}
       \sum_{z\in\mathcal Z}\left(\frac{z}{P(\mathbf j)}\right),\\
 \mathcal H_p(\mathbf t;D)
 &=\frac1{L^p}\sum_{\substack{\mathbf j\\\operatorname{sf}(P(\mathbf j))>D}}
       \sum_{z\in\mathcal Z}\left(\frac{z}{P(\mathbf j)}\right).
 \end{aligned}
 \tag{7}
$$

第二个等号来自 Jacobi 符号对分母的乘法性，不要求各模数互素。删项后仍除以原来的 $L^p$。尤其不能把内层分母直接换成平方自由部分，否则会丢失不互素处的零值。

**定理 2。** 对所有表中允许的指标和每组独立平移，

$$
 \left|\mathcal H_p(\mathbf t;D)-I_n\right|<e^{-0.01n}
 \tag{8}
$$

在下列两组参数成立。

| $p$ | $L$ | $D$ | $n$ 的下限 |
|---:|---:|---:|---:|
| 2 | $2^{\lceil 0.70n\rceil}$ | $2^n$ | $4096$ |
| 12 | $2^{\lceil 0.54n\rceil}$ | $9^n$ | $2^{31}$ |

第二行采用 [3] 定理 1.1。第一行只需要第 4.1 节的初等估计。

## 4　对所有非平方标签作统一估计

若 $z\in\mathcal Z$ 不是平方，写 $z=d v^2$，$d>1$ 平方自由。因 $z\equiv1\bmod8$，亦有 $d\equiv1\bmod8$，特别地 $d\ne3$。取

$$
 q=d/\gcd(d,3)>1,\qquad w=\prod_{\substack{\ell\mid z\\\ell\nmid 3d}}\ell
 \quad(\ell\text{ 为素数}).
$$

则 $q$ 是奇平方自由数，$(q,6w)=1$，$qw^2\le z$。由二次互反律和 $v_j\equiv1\bmod3$，

$$
 \left(\frac{z}{v_j}\right)
   =\left(\frac{v_j}{q}\right)\mathbf1_{\{(v_j,w)=1\}} .
 \tag{9}
$$

$\chi(a)=\left(\frac a q\right)$ 是模 $q$ 的本原非主特征。这可逐素数看出，每个局部分量都是非平凡的 Legendre 符号。对互素条件作 Möbius 反演。每个 $e\mid w$ 的条件 $e\mid6j+1$ 在 $J_t$ 中给出一个剩余类，长度 $L_e\le L/e+1$。沿该类的步长为 $6e$，模 $q$ 可逆，故内和乘去一个模为 1 的常数后是 $\chi$ 在连续整数上的和。

### 4.1　有限 Fourier 求和

对任意长度，本原二次特征在一段连续整数上的和的绝对值至多
$\sqrt q(1+\log q)$。这里简述证明。按中国剩余定理，完整 Fourier 系数分解为各素数处的 Gauss 和的乘积。对频率零的局部分量，该和为零。其他频率下，模 $\ell$ 的非平凡 Legendre 符号 $\chi_\ell$ 满足

$$
 \left|\sum_{a\bmod\ell}\chi_\ell(a)e^{2\pi i a/\ell}\right|^2
 =\sum_{u\ne0}\chi_\ell(u)
       \sum_{v\ne0}e^{2\pi i (u-1)v/\ell}=\ell .
$$

所以完整 Fourier 系数的模至多 $\sqrt q$，零频为零。频率为 $h$ 的区间几何和至多为 $q/(2\min(h,q-h))$，Fourier 反演和调和和上界给出所称估计。

由 $2^{\omega(w)}\le w$ 和 $qw^2\le z$，

$$
 |C_t(z)|\le\frac{2^{\omega(w)}\sqrt q(1+\log q)}{L}
       \le\frac{\sqrt z(1+\log z)}L
       \le\frac{2nX}{L}\qquad(n\ge4096).
 \tag{10}
$$

其中 $\omega$ 计不同素因子。末步用 $z<s^2+s<X^2+X$。由 (5)，取 $p=2$ 时

$$
 |\mathcal M_2-I_n|
 \le (9/8)^n(2nX/L)^2
 < 4n^2e^{-0.0412n}<e^{-0.036n}.
 \tag{11}
$$

这里使用 $\log(9/8)<0.118$，$2\log(3/2)<0.811$，$\log2>0.693$。

### 4.2　用显式 Burgess 界缩短模数区间

本节取 $n\ge2^{31}$ 与 $L=2^{\lceil0.54n\rceil}$。先记录

$$
 \log z<0.812n,\qquad \omega(z)<0.048n.
 \tag{12}
$$

后一项因为若 $h=\omega(z)\ge0.048n$，则 $z\ge h!$，且
$\log(h!)\ge h(\log h-1)>0.812n$，矛盾。

若 $q<e^{0.1n}$，每段特征和按整周期分去后至多为 $q$，于是
$|C_t(z)|\le 2^{0.048n}e^{0.1n}/L<e^{-0.011n}$。

若 $q\ge e^{0.1n}$，采用 [3] 定理 1.1 的参数 $r=3$。该处要求
$q\ge\max(10^{1145},\exp(\exp(a(3))))$，其中
$a(3)=2\log2\,(3\cdot3.0758+1.38402\log12-1.5379)<16$。因 $0.1n>e^{16}$，满足要求。使用放宽后的常数 6。由于 $q$ 平方自由，文中 $m_3(q)\le\tau_6(q)=6^{\omega(q)}$，故每个非空段的和至多为

$$
 6 L_e^{2/3} q^{1/9}(\log q)^{1/6}
             72^{\omega(q)/9}\left(q/\varphi(q)\right)^{1/3}.
 \tag{13}
$$

为控制非本原部分，不直接把右侧乘上全部约数的个数。对于 $e\le L$，有

$$
 \sum_{\substack{e\mid w\\ e\le L}} L_e^{2/3}
 \le(2L)^{2/3}\prod_{\ell\mid w}(1+\ell^{-2/3})
 \le(2L)^{2/3}\exp(3n^{1/3}).
$$

末步把第 $i$ 个素因子下界为 $i+1$，再用积分估计。且
$q/\varphi(q)\le 1+\omega(q)\le n$。对 $e>L$，每个非空段长度只有 1，直接按 $2^{0.048n}$ 计。归一化后得到

$$
 |C_t(z)|\le
 6\cdot 2^{2/3} n^{1/2}e^{3n^{1/3}}
 \exp\left\{n\left(-0.18\log2+
     \frac{0.812+0.048\log72}{9}\right)\right\}
 +2^{0.048n}/L .
$$

用 $\log72<4.277$，大括号内的线性系数小于 $-0.0117$。前因子的对数小于 $0.0001n$。加上余项仍有

$$
 |C_t(z)|<e^{-0.011n},\qquad
 |\mathcal M_{12}-I_n|\le|\mathcal Z|e^{-0.132n}<e^{-0.014n}.
 \tag{14}
$$

这些估计对平移位置一致。只有下一节删除部分元组时需要上限 $t_i\le L$。

## 5　删除小平方自由部分

每个元组的内和绝对值至多 $|\mathcal Z|$，所以只需计数。令 $B=13L$，则 $v_j\le B$。

### 5.1　二阶版本

对两个正整数 $v_1,v_2\le B$，将它们分别写成 $g h x^2,g k y^2$，其中 $g$ 是两个平方自由部分的最大公因子。于是 $\operatorname{sf}(v_1v_2)=hk$。忽略互素、平方自由和剩余类条件，只会增大计数。满足 $hk\le D$ 的有序对数至多为

$$
 B\sum_{g\le B}\frac1g\sum_{hk\le D}\frac1{\sqrt{hk}}
 \le 2B(1+\log B)(1+\log D)\sqrt D .
$$

对 $D=2^n$，$1+\log B,1+\log D<n$。故

$$
 |\mathcal H_2-\mathcal M_2|
 \le26n^2(9/8)^n\sqrt D/L
 <26n^2e^{-0.0206n}<e^{-0.015n}.
 \tag{15}
$$

结合 (11) 即得 (8) 第一行。这里已删除所有相同模数配对及所有使乘积为平方的非相同模数配对。

### 5.2　十二阶版本

置 $P_{\max}=B^{12}$。对任意 $P$，有序十二因子分解数满足

$$
 \tau_{12}(P)\le e^{7\,000\,000}P^{1/5}.
 \tag{16}
$$

对素数 $\ell\ge12^5$，$\tau_{12}(\ell^a)=\binom{a+11}{11}\le12^a\le\ell^{a/5}$。对较小素数，每一个的比值至多为
$\sum_{a\ge0}\binom{a+11}{11}2^{-a/5}=(1-2^{-1/5})^{-12}$，而小素数数目小于 $12^5$，给出 (16)。

允许 $P=d v^2$ 中 $d$ 遍历所有不超过 $D$ 的正整数，则 $P\le P_{\max}$ 的候选数至多 $2\sqrt{P_{\max}D}$。乘上 (16)，取 $D=9^n$，有

$$
 |\mathcal H_{12}-\mathcal M_{12}|
 \le 2 e^{7\,000\,000}\,13^{8.4}\,(9/8)^n3^n L^{-3.6}
 <e^{-0.12n}.
 \tag{17}
$$

最后用 $\log3<1.099$，$\log2>0.693$，$n\ge2^{31}$。结合 (14) 即得第二行。证毕。

## 6　只用彼此互素的平方自由模数

本节给出另一种二阶版本。它不使用 [3]，并且在内层和中只出现本原二次特征。为此适当延长平移区间。

**定理 3。** 取 $n\ge4096$，本节改取 $L=2^{\lceil0.80n\rceil}$，$L\le t_1,t_2\le2L$。对 $i\in J_{t_1}$，$j\in J_{t_2}$，只保留 $v_i v_j$ 平方自由的有序对，记此集合为 $\mathcal P$。则

$$
 |\mathcal P|>\tfrac12 L^2,\qquad
 \left|\frac{1}{|\mathcal P|}
 \sum_{(i,j)\in\mathcal P}\ \sum_{z\in\mathcal Z}
    \left(\frac{z}{v_i v_j}\right)-I_n\right|<e^{-0.02n}.
 \tag{18}
$$

这里 $v_i,v_j$ 均平方自由且互素。乘积大于 $36L^2$，每个内层特征均为以该乘积为导子的本原二次特征。即使两平移相同，相同模数对也已全部删除。

**证明第一步，保留率。** 令 $B=19L$，所有模数均不超过 $B$。一对被删除，只可能因为某个素数 $\ell\ge5$ 的平方整除任一分量，或它同时整除两个分量。由于模数按公差 6 排列，被删除的比例至多

$$
 2\sum_{5\le\ell\le\sqrt B}\left(\frac1{\ell^2}+\frac1L\right)
  +\sum_{5\le\ell\le B}\left(\frac1\ell+\frac1L\right)^2
 \le 0.42+\frac{2\sqrt B}{L}
             +\frac{2(1+\log B)}{L}+\frac{B}{L^2}<\tfrac12 ,
$$

两个和都只对素数求和。用到了
$\sum_{\ell\ge5}\ell^{-2}\le\sum_{a\ge0}(5+2a)^{-2}\le1/25+1/10$。

**第二步，在附加整除条件下保留消去。** 固定非平方 $z\in\mathcal Z$，令 $E_0=2nX$。对任意正整数 $d$，有

$$
 \left|\sum_{\substack{j\in J_t\\d\mid v_j}}
       \left(\frac{z}{v_j}\right)\right|\le\min(B/d,E_0).
 \tag{19}
$$

计数界显然。若 $d$ 与 6 不互素，和为空。若 $d$ 与 $z$ 有公因子，所有项为零。其余情形中，把 (9) 的反演条件 $e\mid v_j$ 和 $d\mid v_j$ 合并，所得等差数列步长仍与 $q$ 互素，故 (10) 归一化之前的界原样适用。

**第三步，同时筛去平方因子和公因子。** 记 $\mu_{\rm M}$ 为 Möbius 函数。对平方自由 $c_0\le B$，定义

$$
 S_t(c_0,z)=
 \sum_{\substack{j\in J_t\\c_0\mid v_j}}
 \mu_{\rm M}^2(v_j)\left(\frac{z}{v_j}\right).
$$

展开 $\mu_{\rm M}^2(v_j)=\sum_{e^2\mid v_j}\mu_{\rm M}(e)$。非零项中写 $e=ab$，其中 $a=(e,c_0)$，则 $a\mid c_0$，$(b,c_0)=1$，且 $\operatorname{lcm}(c_0,e^2)=c_0ab^2$。由 (19) 和递减函数的积分上界，

$$
 \begin{aligned}
 |S_t(c_0,z)|
 &\le\sum_{a\mid c_0}\sum_{b\ge1}\min\left(E_0,\frac B{c_0ab^2}\right)\\
 &\le2\sqrt{BE_0/c_0}\prod_{\ell\mid c_0}(1+\ell^{-1/2}).
 \end{aligned}
$$

再对互素条件反演，得到

$$
 \begin{aligned}
 \left|\sum_{(i,j)\in\mathcal P}\left(\frac{z}{v_i v_j}\right)\right|
 &=\left|\sum_{c_0\le B}\mu_{\rm M}(c_0)
                  S_{t_1}(c_0,z)S_{t_2}(c_0,z)\right|\\
 &\le 4BE_0\, e^6(1+\log B).
 \end{aligned}
 \tag{20}
$$

为验证最后一步，把 $\prod_{\ell\mid c_0}(1+\ell^{-1/2})^2$ 展成对平方自由约数的和。对每个约数 $d$，$1/c_0$ 在其倍数上的和至多为 $(1+\log B)/d$。剩下的乘积至多为
$\prod_\ell(1+2\ell^{-3/2}+\ell^{-2})\le e^6$，因为 $\sum_{m\ge2}m^{-3/2}\le2$。

**第四步，恢复整个区间。** 对平方 $s^2$，每个保留对的符号仍为 1。其余候选的总误差除以 $|\mathcal P|$ 后，由 (5) 和 (20) 至多为

$$
 304 e^6 n^2 (9/8)^n X/L
 <304 e^6 n^2 e^{-0.0304n}<e^{-0.02n}.
$$

用到了 $1+\log B<n$、$\log(3/2)<0.406$。证毕。

## 7　移动上取整中心后的稀疏性与直线约束

前面移动的是模数。现在保持 $n,s,R$ 及模数区间不动，改变数列所在的实区间。令

$$
 T=\left\lfloor s^{1/3}/4\right\rfloor,\qquad
 W=Y+t,\quad -T\le t\le T,\qquad
 \mathcal Z_W=\{z\equiv1\pmod8:(Q-1)W<Rz<QW\}.
$$

只在 $t=0$ 时，$W$ 才是原问题的真实上取整。把 (18) 左边绝对值内的平均项改为对 $\mathcal Z_W$ 求和，记为 $J(W)$。以下结论对定理 3 的任一允许模数区间选择成立。

**定理 4。** 对 $n\ge4096$，把 $J(Y+t)>1/(3n^2)$ 的整数 $t$ 称为命中。则

1. 命中恰好等价于 $\mathcal Z_{Y+t}$ 含有奇数平方。若未命中，$|J(Y+t)|<e^{-0.02n}$。
2. 将每个命中平方写成 $(s+d)^2$。所有点 $(d,t)$ 在同一条直线上，命中的 $t$ 至多组成两段公差相同的有限等差数列。
3. 设命中位置总数为 $M$。则
$$
 M<2+2\sqrt{2X/R},\qquad
 \frac{M}{2T+1}< e^{-0.075n}.
 \tag{21}
$$

**证明。**

**识别平方。** 有 $W<2X<Q$ 及 $Q/R<s$。对任一 $z\in\mathcal Z_W$ 写 $u=QW-Rz$，则 $0<u<W$ 且

$$
 |z-s^2|=\frac{|Qt+A-u|}{R}<(T+1)s.
$$

因此 $s^2/2<z<2s^2$，如 $z=(s+d)^2$，取正平方根必有 $|d|\le T$。每个窗口宽度 $W/R<2X/R<s$，小于该范围内的相邻平方间距，至多有一个平方。反过来同一平方也只对应至多一个 $W$，因为 $W<Q$。数列长度仍至多是 $(9/8)^n$，由 $1+2X/(8R)$ 即见。又 $\sqrt z(1+\log z)<2nX$，故定理 3 中对全部非平方项的误差界仍成立。

若含平方 $b_0^2$，有 $b_0<2X$。此时它未必是 3 的幂，需估计筛后与 $b_0$ 互素的模数对比例。令
$$
 \delta=\prod_{\ell\mid b_0,\ \ell\ge5}(1-1/\ell),\qquad
 \epsilon=2X/L .
$$
这里及以下 $\ell$ 均为素数。按素数大小排列，有 $\delta\ge1/(1+\omega(b_0))>1/n$，且 $\epsilon<n^{-15}$。由互素条件反演，每个模数区间中与 $b_0$ 互素的比例与 $\delta$ 相差不超过 $\epsilon$。若 $\ell\nmid b_0$ 且 $\ell\ge5$，再加上 $\ell^a\mid v_j$ 的要求，比例与 $\delta/\ell^a$ 相差同样不超过 $\epsilon$。这里误差按原来长度 $L$ 归一化，因每项取整误差至多 1，反演项数至多 $b_0$。

在两侧都与 $b_0$ 互素的配对中，对每个 $\ell\le n^4$，筛除某侧有平方因子或两侧有公因子的比例至多
$$
 2(\delta/\ell^2+\epsilon)(\delta+\epsilon)
       +(\delta/\ell+\epsilon)^2
 \le 3\delta^2/\ell^2+10\epsilon .
$$
若 $\ell\mid b_0$，对应损失为零。合计至多 $0.42\delta^2+10n^4\epsilon$。对大于 $n^4$ 的素数，直接沿用定理 3 的未加权估计，损失至多
$$
 3/n^4+2\sqrt B/L+2(1+\log B)/L+B/L^2 <4/n^4,\qquad B=19L.
$$
从 $(\delta-\epsilon)^2$ 扣去这两项仍超过 $\delta^2/2$。由于 $|\mathcal P|\le L^2$，平方对 $J(W)$ 的贡献大于 $1/(2n^2)$。扣除非平方项误差后仍大于 $1/(3n^2)$，第一项得证。

**直线约束。** 所有对应点满足

$$
 u=A+Qt-2sRd-Rd^2,\qquad 0<u<W<2X .
 \tag{22}
$$

取三点，按 $d_1<d_2<d_3$ 排序。令 $\Delta$ 为三行 $(1,d_i,t_i)$ 的行列式。把 (22) 代入第三列。二次项给出 Vandermonde 乘积，余项由中间点和两端线性插值之差控制，故

$$
 Q|\Delta|\le R(2T)^3+4XT<Q .
$$

末步利用 $Q/R=s^2/X>s/3$，因此 $R(2T)^3/Q<3/8$，且
$4XT/Q\le (3/4)^n(3/2)^{n/3}<1/2$。由整数性知 $\Delta=0$。任意三点都共线，所以有至少两个点时，所有点在同一条有理直线上。

取直线上的整数格点，加入 $d$ 为偶数的要求后仍沿同一个方向等距排列。$|d|,|t|\le T$ 限制一个区间。在此直线上，$u$ 是严格凹二次式，$u>0$ 限制一个区间，$u<W$ 删去至多一个闭区间。故余下至多两段。反向也成立，因为满足这些条件的点按 (22) 正好给出窗口内的奇平方。空集和单点直接处理。

**计数。** 当 $M\ge3$ 时，取两端及一个中位点。令 $d_-,d_*,d_+$ 为其对应横坐标。由于 $t$ 沿直线变化，中位点的 $u$ 超过端点线性插值的量恰为
$$
 R(d_*-d_-)(d_+-d_*)<2X .
$$
两因子之积至少为 $\lfloor(M-1)^2/4\rfloor$，即得第一条数值界。对于 $M\le2$ 该界显然。再由 $2T+1>s^{1/3}/4$、$s>X/3$、$X/R<(9/8)^n$，
$$
 \frac{M}{2T+1}
 <30\exp\left[-n\left(\frac{\log(3/2)}3-\frac{\log(9/8)}2\right)\right]
 <e^{-0.075n}.
$$
最后用 $\log(3/2)>0.405$，$\log(9/8)<0.118$，$n\ge4096$。证毕。

这个结论约束了固定 $n$ 下改变中心时的全部大值位置。它不限制不同指数 $n$ 的反例密度。若真实中心命中，则相应点为 $(0,0)$，其他命中必须与它共线。仅有原点一个命中的情形依旧允许。

## 8　哪个估计尚未得到

最直接的下一目标可以只使用定理 3。对每个待处理指标，找到一对允许的平移，使

$$
 \sum_{(i,j)\in\mathcal P}\ \sum_{z\in\mathcal Z}
     \left(\frac{z}{(6i+1)(6j+1)}\right)<\tfrac12|\mathcal P|.
 \tag{23}
$$

若原等式成立，所有允许的平移都满足 (23)。若它失败，则对每一对平移，左边都至少是 $(1-e^{-0.02n})|\mathcal P|$。因而在这个问题中，甚至只需对一个位置证明严格上界。三个版本的区间内层都可写为 $z=z_0+8h$ 的短和，模数先定，$z$ 在等差数列中移动。

此处必须区分两种求和顺序。固定非平方 $z$ 后沿模数求和，本文已经给出消去。要排除唯一可能的平方，还需要沿 $z$ 的短区间或其他方向，对包括全部项在内的总和作独立估计。仅将每个模数换成本原导子也不够。即使底层特征本原，完全平方处仍取值 1。

**检验构造是否循环的一个办法。** 人为让 $\mathcal Z$ 包含 $s^2$，再保留其余非平方项和相同的模数条件，(18) 仍给出接近 1 的结果。所以只要一条上界对所有这种人工区间也声称小于 $1/2$，就必有问题。真实端点 $(Q-1)Y/R,QY/R$ 的算术信息仍须进入证明。

## 9　核验边界与参考

配套程序 Waring_Jacobi_Translation_Check.py 检查整数端点、相邻窗口差、Jacobi 互反与反演、平方自由筛、移动中心的行列式约束、两种混合和求值顺序以及显式常数。人工窗口包括含平方和不含平方两类。小指标上的实验不用于断言大指标界，也没有进行到 $2^{31}$ 的逐项枚举。

本次复算包括 299 组端点、8,334 次平移差分、40,960 次 Jacobi 符号比较、132 组平方自由筛检查。在 $56\le n\le106$ 的辅助实验中，按整数平方根检查了 5,644,413 个中心位置。另以人工设置的二次关系测试多点共线及插值。程序没有直接计算大指标的特征和，没有验证 (23) 的全指标上界。

1. 项目前稿《华林取整问题中的分块商、投影秩与低位条件》，Waring_SAC_Block_Quotients_20261228.md，第 1、6 节。只有第 1 节沿用其 SAC 条件。
2. OpenAI，[*Synthetic arithmetic cohomology I. Construction and Riemann–Roch*](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19724)。第 1 节使用前稿依据该预印本局部接触公式所作的推导。
3. E. Hasanalizade、H. Lin、G. Martin、A. Luna Martínez、E. Treviño，[*Explicit Burgess inequalities for cubefree moduli*](https://arxiv.org/abs/2511.17778)，[定理 1.1 与表 1](https://arxiv.org/pdf/2511.17778#page=2)。本文所取的下限比 $10^{1143}$ 更严格，并把 $r=3$ 的常数放宽到 6，以覆盖核对时看到的两版数值。只有第 4.2 节及使用它的十二阶结论依赖此文。
