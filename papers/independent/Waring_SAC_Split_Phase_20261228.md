# 华林取整问题中用两个非负测试函数比较最高导子层

研究续稿　2026 年 12 月 28 日　待独立审阅

## 摘要

**主结果见第 5 节。** 指数 $n$ 只需控制圆分层、窗口和两个时间区间的距离。选定 3 上方一个素位，利用 SAC I 的局部接触定理，把原等式化为一个局部满射问题。余核的局部长度除以目标对象的秩后只可能是 $0$ 或 $\log3/(2\log2)$。前四节先给出与前稿直接衔接的全局推导，第 5 节的局部推导可以单独阅读。

前稿 [1] 通过每个特征各自的权重，把反例指标写成两个第一上同调长度之差。这里保留两个长度，去掉逐特征权重。两个测试函数均非负，极点参数可以完全相同。二者只在一个群标记上相差最高二进位。

取 $n\ge8$，$Q=2^n$，$H=3^n$，$X=H/Q$，令 $B$ 为不超过 $Q/3$ 的最大 3 的幂，$d=H/B$。本文构造两个除子，使
$$
 \boxed{\quad
 \frac{\sqrt d}{\log 3}\bigl(L_{s'}-L_s\bigr)
   = f(-H)-f(-H+Q/2)\in\{-1,0,1\},\quad s=-B,\quad s'=s+Q/2 .
 \quad}                                                          \tag{1}
$$
其中 $f$ 检测模 $Q$ 的最小正代表是否小于 $X$，$L_y$ 为零修正宽度下的第一上同调长度。**原等式在该指标失败当且仅当 $L_{s'}>L_s$。** 这个有向比较保留最高导子层，不需要非平凡零点表。还可以使用与 $n$ 无关的时间测试，代价是群标记要使用 $-3^{n-1}$，判据变成带固定间隔的阈值比较。

这里有两层依赖。有限群计算及由狄利克雷显式公式得到的算术等式不依赖 SAC。把零点和认作两个 SAC 长度之差时，采用 SAC I 定理 2.8(ii) [2] 以及该文在定义 2.6 前引用的临界线输入 [3]。本文未独立验证这两篇预印本的基础证明。本文没有从其他原理证明 $L_{s'}\le L_s$，也没有改善全指标距离下界。

## 1　标记与长度

令 $G=(\mathbb Z/Q\mathbb Z)^\times$，$N=Q/2$，使用归一化计数测度。以 $[g]_Q$ 表示最小正代表。令
$$
 f(g)=\mathbf1_{\{[g]_Q<X\}},\qquad m_y(g)=N\mathbf1_{\{g=y\}},
 \qquad \widehat a(\chi)=\frac1N\sum_{g\in G}a(g)\overline{\chi(g)} .
$$
由于 $A=Q\lceil X\rceil-H=[-H]_Q$，有
$$
 \left\lfloor\frac{H-1}{Q-1}\right\rfloor\ne \lfloor X\rfloor
 \quad\Longleftrightarrow\quad A<X
 \quad\Longleftrightarrow\quad f(-H)=1 .
$$
事实上左式等价于 $H-1\ge(Q-1)\lceil X\rceil$，即 $A\le\lceil X\rceil-1$。$X<Q/2$ 保证 $f(y)$ 和 $f(y+Q/2)$ 不会同时为 1。以下记
$$
                 T(y)=f(y)-f(y+Q/2).
$$
对 $u,v\in C_c^\infty(\mathbb R)$ 取非负实值，设
$$
 q_y(t,g)=e^{-t/2}\bigl(u(t) f(g)+v(t)m_y(g)\bigr),\qquad
 F(t)=\int_{\mathbb R}u(t+z)v(z)\,dz .                              \tag{2}
$$
要求 $F$ 的支集紧含于 $(0,\infty)$，即把 $u$ 放在 $v$ 之后，并使二者支集之间有正间隔。这里的 $q_y$ 是 SAC I 中两轴间的 seam。令两轴的极点宽度分别抵消它的两种质量，从而修正宽度均为 0。由于 $m_y$ 的积分恒为 1，这两项宽度与 $y$ 无关，两个除子可以选完全相同的极点。

按 [2] 记 $L_y=\ell H^1_{\rm arith}(D_y)=\mathcal E(q_y)$。设
$$
 U(\gamma)=\int e^{i\gamma t}u(t)\,dt,\qquad
 V(\gamma)=\int e^{i\gamma t}v(t)\,dt,\qquad
 \Phi(z)=\int F(t)e^{(z-1/2)t}\,dt.
$$
对实 $\gamma$ 有 $\Phi(1/2+i\gamma)=U(\gamma)\overline{V(\gamma)}$。按 SAC I 的算术 Frobenius 约定，圆分层上 $\chi$ 的 Artin 因子对应本原化的狄利克雷特征，未分歧素数 $\ell$ 的值为 $\chi(\ell)$。

写 $y'=y+Q/2$，$Z_\chi$ 为对应完备 $L$ 函数的非平凡零点多重集。直接展开两个能量得
$$
 L_y-L_{y'}=\Re\sum_{\chi\in\widehat G}
    \widehat f(\chi)\big(\chi(y)-\chi(y')\big)
                 \sum_{\rho\in Z_\chi}\Phi(\rho).                   \tag{3}
$$
确实，能量是 $\frac12\sum_{\chi,\gamma}|U(\gamma)\widehat f(\chi)+V(\gamma)\overline{\chi(y)}|^2$。两项自身的平方都与标记位置无关，交叉项展开时的 2 恰好抵消 $1/2$。这也确定了 (3) 的符号与系数。若只把 (3) 右边作为解析量，下面的显式公式计算可直接对复数 $\rho$ 进行。把它与左边的绝对值平方联系起来才用到临界线输入。

## 2　最高导子层的精确比较公式

**引理 1。** 令 $\Lambda(m)$ 为冯·曼戈尔特函数，在素数幂 $\ell^a$ 上等于 $\log\ell$，其他正整数上为零。置
$$
 K_e(t)=\frac{e^{-(1/2+e)t}}{1-e^{-2t}},\qquad
 C_e=\int_0^\infty F(t)K_e(t)\,dt\quad(e=0,1),\qquad
 c_\pm=\frac{C_0\pm C_1}{2}.
$$
则
$$
 \boxed{
 L_{y'}-L_y=
 \sum_{\substack{m\ge3\\m\ {\rm odd}}}
       \frac{\Lambda(m)}{\sqrt m}F(\log m)\,T(my)
                  +c_+T(y)+c_-T(-y) .}                             \tag{4}
$$
若不使用 SAC，可将左边定义为 (3) 右边的相反数。此时公式对任意实函数 $f$ 也成立。$F\ge0$ 时 $c_+\ge c_-\ge0$。

**证明。** 对奇数 $y$ 有 $y'=y(1+Q/2)$。乘数 $1+Q/2$ 生成降模至 $Q/2$ 的核。凡导子整除 $Q/2$ 的特征均不贡献，特别是主特征的极点项完全消失。余下的特征都是模 $Q$ 的本原特征，导子恰为 $Q$，在 2 处无欧拉因子。

写 $\chi(-1)=(-1)^e$。由狄利克雷显式公式 [4，定理 7.1 及其后的说明]，在 $F$ 的支集紧含于正半轴时，
$$
 \sum_{\rho\in Z_\chi}\Phi(\rho)=
  -\sum_{m\ {\rm odd}}\frac{\Lambda(m)}{\sqrt m}\chi(m)F(\log m)-C_e .
                                                                     \tag{5}
$$
为核对方向，取完备因子 $(Q/\pi)^{(z+e)/2}\Gamma((z+e)/2)$。右侧积分线上的 $L'/L$ 展开给出 $-\chi(m)\Lambda(m)$，函数方程移来的共轭项乘 $F(-\log m)=0$。常数导子项乘 $F(0)=0$。对两个伽马对数导数，利用
$$
 \frac{\Gamma'}{\Gamma}(w)=
 \int_0^\infty\left(\frac{e^{-v}}{v}-\frac{e^{-wv}}{1-e^{-v}}\right)dv
 \qquad(\Re w>0)
$$
并作 $v=2t$ 代换，得到
$-\int_0^\infty K_e(t)(F(t)+F(-t))\,dt=-C_e$。因此奇特征所需的唯一改动是将指数 $1/2$ 换为 $3/2$。支集远离零使这些公式中的原点项没有歧义，光滑紧支集保证零点和收敛。

将 (5) 代入 (3)。因 $\chi(y)-\chi(y')$ 自动为较低导子所消去，在奇数 $m$ 上可把特征和补回全群。傅里叶反演给
$$
 \sum_\chi\widehat f(\chi)\chi(m)(\chi(y)-\chi(y'))=f(my)-f(my')=T(my).
$$
用 $C_e=c_++c_-\chi(-1)$ 同样处理伽马项，便得 (4)。证毕。

## 3　两个时间区间与拆开的指数

令 $B=3^j$ 为不超过 $Q/3$ 的最大 3 的幂，$d=3^{n-j}$。则
$$
 Q/9<B\le Q/3,\qquad 3X\le d<9X,\qquad X/Q=(3/4)^n<1/9\quad(n\ge8).
$$
$-B,Q/2-B,B,Q/2+B$ 的最小正代表都大于 $X$，于是 $T(s)=T(-s)=0$。这一步只用 $B$ 的大小。

取任一非负光滑函数 $h$，支集紧含在 $(-1,1)$，并使 $\int h^2=1$。令
$$
  \delta=1/(8d),\quad v(t)=\delta^{-1/2}h(t/\delta),\quad
                       u(t)=v(t-\log d).
$$
于是 $0\le F\le1$，$F(\log d)=1$，且 $F$ 只支撑于距 $\log d$ 小于 $1/(4d)$ 的位置。由 $\log(1+1/d)\ge1/(d+1)$ 和 $-\log(1-1/d)\ge1/d$，没有其他整数的对数进入支集。式 (4) 只剩 $m=d$，$\Lambda(d)=\log3$，而 $ds=-H$。这就证明了式 (1)。

**代价。** 支集宽度是 $1/X$ 量级，原始差值在命中时为 $(\log3)/\sqrt d$。消去逐特征校准后，时间分辨率和小差值仍是实际限制。第 5 节会给出不需要这种时间分辨率的局部版本。

## 4　统一的时间函数

也可以取 $d=3$，$\delta=1/64$，其余函数照第 3 节定义，改用 $y=-3^{n-1}\bmod Q$。这时支集落在 $(\log3-1/32,\log3+1/32)$，其中只有一个整数的对数。用 $e^{-t}<1/2$ 得 $K_0(t)<1$，故
$$
 0\le c_-\le c_+,\qquad c_++c_-=C_0<1/16.
$$
无需假定 $T(y)$ 或 $T(-y)$ 消失。式 (4) 给出
$$
 \left|L_{y'}-L_y-\frac{\log3}{\sqrt3}T(-H)\right|<1/16 .
$$
由于 $(\log3)/\sqrt3>1/2$，对所有 $n\ge4$ 有
$$
                f(-H)=1\quad\Longleftrightarrow\quad
                             L_{y'}-L_y>1/4.                        \tag{6}
$$
这是绝对误差间隔。两个长度可能很大，不能由此断言用固定相对精度计算两个长度就够了。该版本仍向群标记输入了 $n-1$ 次幂。

## 5　只在 3 上方取长度，固定群标记为 $-1$

以下是本稿的主要归约。SAC I 的 “Local intersection multiplicities” 一节提供比全局 Riemann–Roch 更直接的输入。必须区分该节的水平格与上文的两轴上同调对象。本节单独使用 [2] 的 “Local contact” 和 “Local annihilation bounds” 两条定理，后者仅用于第 5.3 节。在该文源码中可按标签 wild:propagation、wild:budget 和 int:displacements 定位。

### 5.1　局部对象与参数

取 $n\ge4$，$E=\mathbb Q(\zeta_Q)$，$w$ 为其任意一个在 3 上方的素位。3 在此不分歧，算术 Frobenius 是 $3\bmod Q$。因为 $v_2(3^{2^k}-1)=k+2$（$k\ge1$，从 $3^2-1=8$ 逐次平方），3 在 $G$ 中的阶为 $2^{n-2}$。所以
$$
 \beta_w=[E_w:\mathbb Q_3]/[E:\mathbb Q]=1/2 .
$$
写 $b=\log3$，$a=\log2$，取相对时间和群标签 $x=(t,g)$，$dx=dt\,dg$，$R(x)=e^t$。定义两个非负函数
$$
 p(t,g)=\mathbf1_{(0,a)}(t)\mathbf1_{\{g=-1\}},\qquad
 q(t,g)=\mathbf1_{(nb,nb+a)}(t) f(g).                              \tag{7}
$$
取水平条件 $P,S$ 分别由 $p,q$ 给出，所有额外的局部钉扎参数均置零，先验条件为零。它们是分段常数，每段解析，断点取左右极限中的较小值，符合局部定理指定的函数类。支集闭包相距为正。这些阶梯函数只用于本节的局部定理。

写 $\bar f=N^{-1}\sum_g f(g)$。两条件合计质量 $a(1/N+\bar f)<2$，故可统一取原文的宽度 $W=2$。用该文的记号，$L(P),L(S)$ 为 $T(2)$ 中的水平格，定义
$$
         J_n=T(2)/(L(P)+L(S)),\qquad A_P=T(2)/L(P).
$$
这些对象的秩、长度均按 [2] 的归一化。这里的 $L(P)$ 是子对象，区别于式 (1) 的实数 $L_s$。$J_n$ 是扭对象。它也是从 $L(S)$ 到 $A_P$ 的自然映射的余核。

### 5.2　单个局部长度的公式

**定理 2（条件于 SAC I 的局部接触定理）。** 对每个 $n\ge4$，
$$
 \boxed{\qquad
 \ell_w(J_n)=\frac{\log3}{2N} f(-3^n),\qquad
 \frac{\ell_w(J_n)}{\operatorname{rk} A_P}
     =\frac{\log3}{2\log2}\,f(-3^n).
 \qquad}                                                         \tag{8}
$$
因此，在 3 上方任取一个素位，原等式成立当且仅当 $L(S)\to A_P$ 在该处的局部范畴中为满射。这里没有要求该映射在其他素位满射。

**证明。** 由 [2] 的局部公式，
$$
 \ell_w(J_n)=\beta_w\int R(x)p(x)\left(\int q(xz)\,d\gamma_w(z)\right)dx .
$$
在此未分歧素位，位移测度 $\gamma_w$ 的正时间部分在 $(kb,3^k\bmod Q)$ 各有质量 $b$，$k=1,2,\ldots$。零和负时间都不能从 $p$ 的支集到达 $q$。当 $0<t<a$ 时，要使 $t+kb\in(nb,nb+a)$，由 $a<b$ 必须且只需 $k=n$。于是对 $p$ 的非零点，内积分等于 $b f(-3^n)$。外积分给
$$
              \int R(x)p(x)\,dx=\frac{1}{N}\int_0^{\log2}e^t\,dt
                                      =\frac1N .
$$
这给出第一式。按 [2] 中 “Modification of a grade” 后的秩公式，$\operatorname{rk} A_P=\mu(P)=a/N$，故第二式成立。局部范畴按局部长度为零的扭对象取商，余核为零正好等价于局部满射。证毕。

在这一表示中，时间窗宽度为 $\log2$，群标记为 $-1$，两个函数的高度都是 1。$n$ 通过圆分层、短区间以及时间差 $n\log3$ 进入。原始长度的非零值依然随 $n$ 指数缩小，除以指定目标的秩后才有固定间隔。不能把归一化宽度 $W=2$ 理解为有限维数为 2。

### 5.3　一个固定的局部检验长度

令 $J[-s]_w\to J$ 表示 [2] 的局部移位映射。取 $s_0=4\log3$，置
$$
            C_n=\operatorname{coker}\big(J_n[-s_0]_w\to J_n\big).
$$
有 $\ell(C_n)=\ell_w(J_n)$。确实，在 [2] “Bounds in a chart” 的每个 3 进轨道中，因两个时间跨度均小于 $b$，每种颜色的活跃点至多一个（按原文用红、蓝区分两个条件）。若各有一个，接触重数为
$$
       b\min(e^{t_1},e^{t_2})\le2b
$$
因为较早的点在 $0<t_1<\log2$，分歧指数为 1。两个条件权重均为 1，因而每侧界至多 $2b$，其和至多 $4b$。无活跃配对时取 0。由局部消灭界定理，移位映射的像在 $w$ 处局部长度为零。局部长度可加，余核又被该时长消灭，故其总长度等于局部长度。这证明了断言。

所以原等式成立有一个具体的充分且必要条件
$$
                \ell(C_n)< \frac{\log3}{2\log2}\,\operatorname{rk} A_P.
                                                                     \tag{9}
$$
若能独立构造 $L(S)$ 到 $A_P$ 的局部满射，或证明 (9)，即可排除对应指标。固定的移位时长并未给出固定大小的算法。宽度、时长和归一化长秩比都可固定，目标对象和局部层仍随 $n$ 改变。

### 5.4　反例在每个子时间段上的必要条件

在 $0\le u<v\le\log2$ 内，只把 $p$ 的时间窗缩为 $(u,v)$，保持 $q$ 不变，所得对象记作 $J_{u,v},A_{u,v}$。相同的单原子计算给
$$
 \frac{\ell_w(J_{u,v})}{\operatorname{rk} A_{u,v}}
      =\frac{\log3}{2}\frac{e^v-e^u}{v-u}\, f(-3^n).                 \tag{10}
$$
每个非空子段都有同一命中状态。特别地，假如有办法对所有这样的子段给出统一上界 $c<\log3$，就能排除反例。取 $v=\log2$、$u\uparrow v$，反例会迫使左边趋于 $\log3$。该充分条件允许 $c$ 大于 (8) 的非零常数，但要求上界对靠近右端点的子段也成立。

这个界对任意标记不能成立。把 $-1$ 换成 $y\in G$，式 (10) 右边的标记变为 $f(3^n y)$。取 $y=3^{-n}\bmod Q$ 即得到命中，所有时间宽度、局部时长和质量均未变化。由此可见，任何仅用这些大小参数的估计都无法提供所需的严格上界。下一步的满射构造必须具体使用固定标记 $-1$ 与短区间的位置。

## 6　结论的边界和复算

第 5 节直接特化 SAC I 已有的局部接触公式。这里的工作是选择两个条件，算出相应的单点判据及统一参数。与第 1 至 4 节的全局长度比较相比，局部公式无须把时间支集缩到相邻整数对数之间，也无须预先把 $-3^n$ 放入标记。另一方面，**用同一条局部公式计算余核，会直接回到待证的 $f(-3^n)$**。完整证明还需独立的满射论证或长度上界。该归约不声称已构造这样的映射，也不把预印本的依赖视为已完成独立审计。

配套 Waring_SAC_Split_Phase_Check.py 仅用 Python 标准库。对 $4\le n\le14$ 的真实窗口和另外两个测试窗口，遍历所有奇数标记，核对 49,128 次有限局部质量、98,256 次误差端点及 209 个时间位移。对 $4\le n\le11$ 另作 6,120 次按奇偶特征分开的最高导子投影核验，使用循环群根和的精确值。三个有符号值均在测试中出现。人工标记的命中不代表原题反例，程序没有直接计算 SAC 对象。

## 参考资料

1. 项目稿《华林取整：SAC 带标记上同调差及高导子层的精确障碍》，2026-12-28，第 3 至 6 节。
2. OpenAI, [Synthetic arithmetic cohomology I. Construction and Riemann–Roch](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/paper.pdf)，2026-12-25 预印本。[同一提交的 LaTeX 原文](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex)，重点见定理 2.8 及 “Displacement measures”、“Local contact”、“Bounds in a chart”、“Local annihilation bounds”。
3. OpenAI, [Artin holomorphy and positive interpolation](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/paper.pdf)，2026-12-25 预印本，SAC I 在谱能量定义之前引用其定理 1.1。
4. Henri Cohen, [Computing L-Functions: A Survey](https://www.numdam.org/item/10.5802/jtnb.920.pdf#page=25)，定理 7.1 及其后说明。
