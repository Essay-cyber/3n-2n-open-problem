# 华林取整问题：多移位素因子的强制分离

独立研究短稿 · 2026-12-26

## 1. 结论及范围

设 $n$ 为正整数，$A$ 为奇整数，满足
$$
 0<A<(3/2)^n,\qquad 3\nmid A,\qquad v_2(3^n+A)\ge n .
$$
原华林取整猜想的任何最小反例满足这些条件（下文并不假设存在反例）。令
$$
 L=\ln n,\quad l=\ln L,\quad h=\ln l,\qquad
 k=\left\lfloor\frac{Ll}{100h}\right\rfloor,
 \quad T=\frac{L^2l^2}{h^2}.
$$
以下所有“充分大”表示绝对的、可从估计中确定但本稿未计算的门槛；对满足条件的 $A$ 一致。只考虑使 $h>0$、$k\ge2$ 的 $n$。

对 $1\le i\le k$，定义 $U_i=A+3^{n-2i}$，令 $\mathcal H$ 为所有整除某一 $U_i$ 且满足 $q\ne2,3,\ \operatorname{ord}_q(9)>k$ 的素数之集。设 $R=\prod_{q\in\mathcal H}q$。则对充分大的 $n$：

1. $\mathcal H$ 内的每个素数只整除一个 $U_i$；
2. $\displaystyle \sum_{q\in\mathcal H}(20+\ln\ln q)>\tfrac45 kL$；
3. $\displaystyle \ln R>0.007T,\quad \max_{q\in\mathcal H}q>0.01T.$

这是一项适用于整个渐近范围的**必要条件**，而非猜想的证明。它把此前只约束 $A$ 本身的 p 进对数光滑性界，推广到随 $n$ 增长的一族移位，且保证大阶素因子不会跨移位重复计数。与 F121 的两个移位 $i=1,2$ 有直接形式联系，但此处的素因子并未被证明落入 F121 的线性 $n$ 素数窗口。不能把 $R$ 直接乘进 F121 那两行整数评价。

## 2. 一条统一的 2 进对数估计

使用 K. Yu, *p-adic logarithmic forms and group varieties II*, Acta Arithmetica 89 (1999), Theorem 1, (1.2), (1.5), (1.8)–(1.11)。
[原文 PDF](https://matwbn.icm.edu.pl/ksiazki/aa/aa89/aa8944.pdf)，[DOI](https://doi.org/10.4064/aa-89-4-337-378)。

记 $S$ 为有限非空的奇素数集，$m=|S|$，$b_q$ 为整数，$|b_q|\le B,\ B\ge3$。若 $\Xi=\prod_{q\in S}q^{b_q}-1\ne0$，则
$$
 v_2(\Xi)<e^{20m}\ln B\prod_{q\in S}\ln q.\tag{2.1}
$$
说明：在 $K=\mathbf Q(\zeta_3)$ 中，素数 2 惰性，$e_{\mathfrak p}=1,\ f_{\mathfrak p}=2,\ [K:\mathbf Q]=2$。对奇素数 $q$，$h'(q)=\ln q$。各个有理素数和 $\zeta_3$ 在 $K^\times/(K^\times)^3$ 中独立：对任意一个素数上方取赋值，分歧指数为 1 或 2，迫使对应指数为 3 的倍数；而 $\zeta_3$ 不是 $K$ 中的立方，因 $[\mathbf Q(\zeta_9):\mathbf Q]=6$。Kummer 理论给出 (1.11) 的扩张次数 $3^{m+1}$，因此 (1.10) 中的 $\omega_3(m)$ 因子可以去除。

为便于给出统一权重，(1.10) 中 $p=2,\ \kappa=2,\ \vartheta=2,\ a=32,\ c=58,\ u=1$。除掉 $\omega_3(m)$ 后系数小于
$$
 \frac{116}{(2\ln2)^3}(128)^m
 \frac{(m+1)^{m+2}}{(m-1)!}\,[4+\ln(2(m+1))].
$$
利用 $m!\ge(m/e)^m$ 得阶乘比至多 $e^{m+1}m(m+1)^2$，并用 $m(m+1)^2\le8^m,\ 4+\ln(2(m+1))\le6\cdot2^m$，系数小于 $1000(2048e)^m<e^{20m}$。于是 (2.1) 成立。这里不需要固定 $m$，因此可以用于随 $n$ 改变的素数集合。

定义正权重 $w(q)=20+\ln\ln q$。由 (2.1)，若 $v_2(\Xi)\ge V>0$，则
$$
 \sum_{q\in S}w(q)>\ln V-\ln\ln B.\tag{2.2}
$$

作为前一日结论的简洁证明，对 $\Xi=(3^n/A)^2-1,\ B=2n,\ S=\{3\}\cup\{q:q\mid A\}$ 使用 (2.2)。这给出 $\sum_{q\in S}w(q)>\ln n-\ln\ln(2n)$。由素数定理，$A$ 的最大素因子对任意固定 $\epsilon>0$ 最终超过 $(1-\epsilon)L l/h$。

## 3. 将 2 进高赋值搬到各个移位

对于 $1\le i\le k$，记
$$
 r_i=v_2(9^i-1)=3+v_2(i),\quad
 D_i=(9^i-1)/2^{r_i},\quad
 B_i=U_i/2^{r_i}.
$$
第一等式由 LTE。因 $r_i<n,\ 2i<n$（充分大 $n$），且
$$
 U_i=3^n+A-3^{n-2i}(9^i-1),
$$
得 $v_2(U_i)=r_i$，所以 $B_i,D_i$ 是正奇整数。更关键的是
$$
 B_i+3^{n-2i}D_i=(3^n+A)/2^{r_i}.
$$
因此取
$$
 \Xi_i=(3^{n-2i}D_i/B_i)^2-1
$$
便有 $v_2(\Xi_i)\ge n-r_i$。它非零：$3^{n-2i}D_i-B_i=(3^n-2\cdot3^{n-2i}-A)/2^{r_i}>0$，因为 $2/9+2^{-n}<1$。

令 $S_i=\{3\}\cup\{q:q\mid D_i B_i\}$。所有底数为奇素数，分解 $\Xi_i+1$ 后指数绝对值不超过 $4n$，例如分子 $3^{n-2i}D_i<3^n$、分母 $B_i<2\cdot3^n$，平方后给出此保守界。从 (2.2) 得
$$
 \sum_{q\in S_i}w(q)>\ln(n-r_i)-\ln\ln(4n)
 =L-O(l).\tag{3.1}
$$
由于 $r_i\le3+\log_2 k=O(l)$，误差在所有 $i,A$ 上一致。

## 4. 利用乘法阶控制重复素因子

对奇素数 $q\ne3$，记 $d=\operatorname{ord}_q(9)$。
- $q\mid D_i$ 当且仅当 $d\mid i$。
- 若 $q\mid B_i$，则 $9^i A\equiv-3^n\pmod q$，特别是 $q\nmid A$。所有这样的 $i$ 若存在，必处在模 $d$ 的同一剩余类中。

所以 $q$ 若 $d>k$，不能出现在任何 $D_i$ 中，而且至多出现在一个 $B_i$ 中。若 $d\le k$，在所有 $S_i$ 中被计入至多 $2k/d+1\le3k/d$ 次。

对于每个 $d\ge2$，所有阶恰为 $d$ 的奇素数都整除 $9^d-1$，且 $q\ge d+1$。设
$$
 g(d)=\frac{20+\ln\ln(d+1)}{\ln(d+1)}.
$$
函数 $(20+\ln t)/t$ 在 $t\ge\ln3$ 上递减，故 $w(q)\le g(d)\ln q$。同阶素数只计一次，有
$$
 \sum_{\operatorname{ord}_q(9)=d}w(q)
 \le g(d)\ln(9^d-1)< d\ln9\,g(d).\tag{4.1}
$$
阶 1 的奇素数不存在。因此所有低阶素数的重复权重之和满足
$$
 \sum_{i\le k}\sum_{\substack{q\in S_i,\ q\ne3\\\operatorname{ord}_q(9)\le k}}w(q)
 \le 3k\ln9\sum_{2\le d\le k}g(d).\tag{4.2}
$$

在 $d\le\sqrt k$ 部分，$g(d)\le g(2)$；在其余部分 $g(d)\le g(\lfloor\sqrt k\rfloor)$。于是
$$
 \sum_{2\le d\le k}g(d)\le(2+o(1))k\frac{\ln\ln k}{\ln k}
 =(2+o(1))k\frac{h}{l}.
$$
最后一步用 $k\sim Ll/(100h)$，故 $\ln k\sim l$，$\ln\ln k\sim h$。由 (4.2) 低阶总权重至多
$$
 (6\ln9+o(1))k^2 h/l
 =\left(\frac{6\ln9}{100}+o(1)\right)kL.
$$
素数 3 另贡献 $k w(3)=o(kL)$。从 (3.1) 总权重中扣去，剩余高阶素数只出现一次：
$$
 \sum_{q\in\mathcal H}w(q)
 \ge (1-6\ln9/100-o(1))kL >0.8 kL.
$$
注意这个扣减法控制的是**重复计数后的总量**，而非声称每个移位都单独有同样强的高阶贡献。

## 5. 推出素数积、最大素因子的量级

由于每个 $q\in\mathcal H$ 都大于 $k+1$，有 $w(q)\le g(k)\ln q$。故
$$
 \ln R > 0.8 kL/g(k)=(0.008+o(1))T>0.007T.
$$
设 $P=\max\mathcal H$。若 $P\le0.01T$，由素数定理和单调性，
$$
 \sum_{q\in\mathcal H}w(q)\le \pi(0.01T)w(0.01T)
 =(0.005+o(1)) L^2l/h .
$$
另一方面 $0.8kL=(0.008+o(1))L^2l/h$，矛盾。因此 $P>0.01T$。证明完成。

## 6. 补充：真实整数商也不能过于光滑

令 $Y=(3^n+A)/2^n\in\mathbf Z$，则
$$
 0<\Lambda=\ln Y-n\ln(3/2)=\ln(1+A/3^n)<2^{-n}.
$$
用 E. M. Matveev, *An explicit lower bound for a homogeneous rational linear form in the logarithms of algebraic numbers, II* (2000), Corollary 2.3 [原文 DOI](https://doi.org/10.1070/IM2000v064n06ABEH000314)，选择正素数底数 $S'=\{2,3\}\cup\{q:q\mid Y\}$，各高度 $\ln q$，实数域次数 1，普通指数界 $B^*\le2n$（系数为 $v_q(Y)$ 加上 2、3 的对应 $\pm n$）。$\Lambda\ne0$，该定理的常数可取 $2^{6|S'|+20}$，指数增长。于是
$$
 \sum_{q\in S'}\ln\ln q+O(|S'|)\ge \ln n-O(\ln\ln n).
$$
同样由素数定理得到 $Y$ 的最大素因子 $>(1-\epsilon)Ll/h$（任意固定 $\epsilon>0$，充分大 $n$）。

由于 $\gcd(A,Y)\mid3^n$，两集合除固定素数 2、3 外互不相交；合计权重可推出 $AY$ 的最大素因子 $>(2-\epsilon)Ll/h$。此推论允许 $3\mid A$，只需从重叠中扣除固定素数 3。它不说明每个乘积都满足 F121 的指定窗口条件。

## 7. 与已有结果的关系和下一步

- F121 需要 $i=1,2$ 的特定线性 $n$ 素数窗口内的乘积，其对数下界约 $0.25584n$ 才能直接排除反例。F123 §13 已强调不能用单个大素因子代替指定窗口乘积。
- 上述定理保证多移位中出现互不重复的大阶素因子，而其可证明的对数总量仍仅为 $O((\ln n)^2(\ln\ln n)^2/(\ln\ln\ln n)^2)$ 量级的**下界**，没有达到与 $n$ 成正比，更没有控制它们落于特定窗口。没有得到新的全指标距离底数或可用的有限门槛。（这里的 $O$ 描述本稿所证下界的大小，并不是 $R$ 的上界。）
- 现在明确的研究目标是：能否构造单个共同的非零整数评价，让跨移位的大阶素因子同时贡献；或者另行研究移位的高阶素因子在 $p\asymp n$ 的分布。不能在未经证明共用评价时把乘积当作 F121 的 $P$。
- 本轮只对五组人工构造的 2 进同余样本，用 JavaScript BigInt 检查归一化等式、模 9 阶及素数重复次数，全部吻合。这些样本并非反例、没有扫描任何实际 $n$ 区间；主体结论由上述证明给出。
- 不主张文献首创；这是基于已有有效定理、面向当前项目的独立推导。

