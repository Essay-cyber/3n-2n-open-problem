# 华林取整问题的固定深度判据与逐步满射

研究续稿　2026 年 12 月 28 日　待独立审阅

## 摘要

取 $n\ge4$。前稿 [1] 把华林取整等式化为 3 上方一个素位的局部满射问题。本稿把目标缩到**在一个固定深度上找到非零像**，并给出同一对象上的逐步映射。主要结果为

1. 在等长时间窗内用指数函数调整两个条件的高度。若第二个高度参数比第一个大 1，在深度 $\log 3$ 上，指定映射只有满射和零映射两种可能。原等式成立对应满射。因目标非零，只需证明映射不为零。
2. 一般高度下，由两条下降链得到局部截断长度的下界。它是一个矩形内平行于反对角线的条带面积。证明允许任意满足宽度要求的附加先验条件，且不要求把过滤分裂成直和。
3. 固定宽度 2 和深度 $2\log3/3$，可把 $n\log3$ 的一次比较分解成 $n$ 次时间差为 $\log3$ 的满射。在完整直和中，对每个目标标签，唯一非零分量的目标与源的长度比大于一半。短区间的补集能否到达指定标签，仍须单独判断。

全文把 SAC I [2] 的局部接触定理、局部消灭界及其所在范畴的性质作为输入，没有独立证明这些预印本结论。第 7 节的有限维模型不依赖 SAC。本文没有排除孤立反例。

## 1　对象与主判据

设
$$
 Q=2^n,\quad H=3^n,\quad X=H/Q,\quad G=(\mathbb Z/Q\mathbb Z)^\times,
 \quad N=|G|=Q/2,\quad a=\log 2,\quad b=\log 3 .
$$
$[g]_Q$ 表示最小正代表。记
$$
 F=\{g\in G:[g]_Q<X\},\qquad r=[-3^n]_Q=Q\lceil X\rceil-H .
$$
因 $X$ 非整数且 $(H-1)/(Q-1)\ge X$，原等式
$$
             \left\lfloor\frac{H-1}{Q-1}\right\rfloor=\lfloor X\rfloor
                                                                     \tag{1}
$$
失败当且仅当 $H-1\ge(Q-1)\lceil X\rceil$，即 $r<X$。因此问题是排除 $r\in F$。

取 $E=\mathbb Q(\zeta_Q)$，$w$ 为 3 上方任一素位。沿用 [2] 的水平格 $L(P)\subset T(W)$、局部移位 $[-s]_w$、归一化秩及长度。工作在该文 “Local intersection multiplicities” 节指定的系统及扩张中，采用该节关于相容限制族的全部假设。$W$ 是归一化宽度。这里没有额外的钉扎参数，除特别说明外先验为零。

对 $j\ge0$、$U\subset G$、$h>0$，令 $P_j(U,h)$ 表示下列水平条件
$$
 p_j(t,g)=h e^{-(t-jb)}\mathbf1_{\{0<t-jb<a\}}\mathbf1_U(g).
                                                                     \tag{2}
$$
单元素集合可直接写其元素。断点取 0，满足分段解析及取较小单侧极限的要求。时间内形状是本稿的选择，区别于 [1] 的常高度窗。以 $dt\,dg$ 为测度，$dg$ 是概率测度。由 $\int_0^a e^{-t}dt=1/2$，有
$$
                 \mu(P_j(U,h))=\frac{h|U|}{2N}.
$$

**定理 1（固定深度的零或满判据）。** 令 $W=2$，$P=P_0(-1,1)$，$S=P_n(F,2)$，$A=T(2)/L(P)$。设
$$
 R=A/A[-b]_w,\qquad
 \psi_n:L(S)\ \longrightarrow\ T(2)\ \longrightarrow\ A\
                                      \longrightarrow\ R .
$$
则 $\ell(R)=b/(4N)>0$，并且
$$
 \boxed{\quad
 \operatorname{im}\psi_n=
 \begin{cases}
 R,&r\notin F,\\
 0,&r\in F .
 \end{cases}
 \quad}                                                             \tag{3}
$$
因此 (1) 等价于 $\psi_n\ne0$。这里非零是范畴中的非零态射。若要用单个截面证明它，必须给出一个在相应对象中有效、且投影后非零的见证。不能把非零秩的源对象当成见证。

定理 1 将由第 3 节的截断长度估计推出。其宽度条件来自 $\mu(P)+\mu(S)\le 1/(2N)+1<2$。

## 2　从局部接触定理取得的输入

令 $D$ 为任意有效水平先验，$P,S$ 为支集分离的两个增量，要求 $W>\mu(D+P+S)$。记
$$
 A_D(P)=L(D)/L(D+P),\qquad
 J=J_D(P,S)=L(D)/(L(D+P)+L(D+S)).
$$
前者是秩为 $\mu(P)$ 的丛，后者是扭对象。设 $\beta=\beta_w=1/2$。确实，3 不分歧，并由 $v_2(3^{2^k}-1)=k+2$（$k\ge1$）知 3 在 $G$ 中的阶为 $2^{n-2}$，除以 $N$ 即得 $\beta$。算术 Frobenius 作用为乘以 3。

下列结论均取自 [2]，具体位置见文末。

- 移位函子正合，移位映射自然，扭对象的长度在移位下保持。对丛 $B$，有 $\ell(B/B[-s]_w)=\ell_w(B/B[-s]_w)=\beta s\operatorname{rk}B$。被该时长消灭的对象在 $w$ 上的局部长度就是总长度。
- 局部长度在短正合列中可加，接触对象有素位分解。取 $w$ 分量对其子商正合。两增量的水平格交为施加两个增量所得的水平格。
- 在本圆分层的 $w$ 处，正时间的位移测度由 $(mb,3^m)$ 上质量为 $b$ 的原子组成，$m=1,2,\ldots$。局部接触长度按 $\beta\int e^t p(x)\int q(xz)\,d\gamma_w(z)\,dx$ 计算，与允许的先验无关。

具体取 $0\le j<l$，$P=P_j(g,h)$，$S=P_l(U,k)$。记
$$
 \eta=\frac1{2N},\qquad c=3^j b,\qquad
 \chi=\mathbf1_{\{3^{l-j}g\in U\}} .
$$
由于 $a<b$，从第一个时间窗进入第二个的位移只能是 $(l-j)b$。若相对时间为 $u\in(0,a)$，两个高度分别为 $he^{-u},ke^{-u}$。故
$$
 \ell_w(J)=\beta\eta c\,hk\chi,\qquad
 \operatorname{rk} A_D(P)=\eta h .                                 \tag{4}
$$
这里用到了 $e^{jb+u}e^{-2u}=3^j e^{-u}$。

更重要的是，任一高度子矩形都能使用下述包含式。写
$$
 K(x,y)=L(D+P_j(g,x)+P_l(U,y)),\qquad 0\le x\le h,\quad0\le y\le k,
$$
零高度表示不加条件。对 $x'\ge x,\ y'\ge y$，在 $w$ 的局部范畴中有
$$
 K(x,y)[-c(x'-x+y'-y)]_w
              \subset K(x',y)+K(x,y').                              \tag{5}
$$
事实上每个未分歧轨道在每个窗中至多遇到一个点。若配对，重数为 $be^{jb+u}$，乘以两个增量的高度，分别给 $c(x'-x)$ 和 $c(y'-y)$。这是 [2] 的两个消灭界，取和即可。原点 $(x,y)$ 已经施加的条件计入先验，故 (5) 在每个子矩形均有效。这正是选择 (2) 的理由。

## 3　截断长度的条带下界

对扭对象 $M$ 定义
$$
       d_s(M)=\ell(\operatorname{coker}(M[-s]_w\longrightarrow M)),
                         \qquad s\ge0.
$$
下文在 $w$ 处作局部计算。接触对象只需保留 $w$ 分量来计算 $d_s$，因为其他素位分量上的这个移位是同构。若 $H$ 是 $M$ 的子商，则 $d_s(H)\le d_s(M)$。对商对象由右正合性和自然性得到，对子对象则用移位保持长度，把余核长度改写成核长度，再用核的单射。特别地，若 $H$ 的 $w$ 分量被时长 $s$ 消灭，便有
$$
                         d_s(M)\ge\ell_w(H).                        \tag{6}
$$

**定理 2。** 沿用第 2 节的条件，假设 $0<h\le k$。对 $z\ge0$ 定义
$$
 \Phi_{h,k}(z)=
 \begin{cases}
 hz,&0\le z\le k-h,\\
 hk-(h+k-z)^2/4,&k-h\le z\le h+k,\\
 hk,&z\ge h+k.
 \end{cases}
$$
则对所有 $s\ge0$，
$$
 \boxed{\quad
 \beta\eta c\chi\,\Phi_{h,k}(s/c)
      \ \le\ d_s(J)\ \le\
          \beta\eta c\chi\,\min\{h s/c,hk\}.
 \quad}                                                            \tag{7}
$$
特别地，两边在 $s\le c(k-h)$ 或 $s\ge c(k+h)$ 时相等。中间区间不声称有等式。

**上界。** $J$ 是 $A_D(P)$ 的商，所以截断长度不超过 $\beta s\eta h$，又不超过 (4)。$\chi=0$ 时即为零。以下设 $\chi=1$。

### 3.1　两条下降链的交

取正网格步长 $\delta$。将 $[0,h],[0,k]$ 从 0 开始各按步长 $\delta$ 分割，最后一段可以较短。分点为 $x_i=\min(i\delta,h)$、$y_j=\min(j\delta,k)$，终点下标为 $m,d$。本节 $i,j$ 均为网格下标，式 (4) 的常数 $c$ 不变。置
$$
 K_{ij}=K(x_i,y_j),\qquad V_{ij}=\operatorname{im}(K_{ij}\to J),
 \qquad G_t=\sum_{i+j\ge t}V_{ij}.
$$
$G_0=J$，$V_{mj}=V_{id}=0$。平行于反对角线的一层满足
$$
 \ell_w(G_t/G_{t+1})=
 \beta\eta c\sum_{\substack{i+j=t\\ i<m,\ j<d}}
           (x_{i+1}-x_i)(y_{j+1}-y_j).                               \tag{8}
$$
证明如下。每个 $K_{ij}/(K_{i+1,j}+K_{i,j+1})$ 是以 $K_{ij}$ 对应条件为先验的小接触对象。对 $i+j=t$ 取直和，有到 $G_t/G_{t+1}$ 的自然满射。用 (4) 得到右端作为上界。再对 $t$ 求和，左边为 $\ell_w(J)$，右边面积之和恰为 $hk$ 乘 $\beta\eta c$。所有差值非负且总和为零，所以逐层相等。这里没有预设格子之间线性独立。

### 3.2　移位跨过多少层

对任意整数 $q\ge1$ 有
$$
                  G_t[-cq\delta]_w\longrightarrow J
           \quad\text{的像在局部包含于 }G_{t+q-1}.                 \tag{9}
$$
$q=1$ 由自然性成立。对 $q\ge2$，在 $K_{ij}$ 中取下降链
$$
 U_e=K_{\min(i+e,m),j},\qquad
 V'_e=K_{i,\min(j+e,d)}\qquad(e\ge0).
$$
由 (5)，移位后的像对每个 $1\le e\le q-1$ 都在 $U_e+V'_{q-e}$ 内。终点之后只重复终点，实际所需时长只会缩短。使用模律可得
$$
 \bigcap_{e=1}^{q-1}(U_e+V'_{q-e})
       =\sum_{e=0}^{q-1}\big(U_e\cap V'_{q-1-e}\big).               \tag{10}
$$
为说明 (10)，依次取前 $r$ 项的交。结果为
$$
            U_r+\sum_{e=0}^{r-1}(U_e\cap V'_{q-1-e}).
$$
$r=1$ 显然。与 $U_{r+1}+V'_{q-r-1}$ 取交时，旧和式的各项均在 $V'_{q-r-1}$ 中，且 $U_{r+1}\subset U_r$。两次应用模律即得递推。取 $r=q-1$ 即为 (10)。

右边各交恰对应两个条件同时增加。若有一项碰到终点，其像在 $J$ 中为零。其余项的网格下标之和为 $i+j+q-1$。对 $i+j\ge t$ 取和，用移位正合性和自然性，得到 (9)。

### 3.3　取极限

固定 $s>0$，取 $q=\lfloor s/(c\delta)\rfloor$，令 $\delta$ 趋于零。(9) 说明 $G_t/G_{t+q-1}$ 在 $w$ 处被时长 $s$ 消灭。因此 (6)、(8) 给出任意 $q-1$ 个连续层的面积下界。令 $t\delta\to u\ge0$，网格内每点的坐标和与左下角的坐标和相差至多 $2\delta$。边界直线面积为零，故
$$
 d_s(J)\ \ge\ \beta\eta c\,
 \operatorname{area}\{(x,y)\in[0,h]\times[0,k]:u\le x+y\le u+s/c\}.
$$
当 $z=s/c\le h+k$ 时取 $u=(h+k-z)/2$。若 $z\le k-h$，每条竖线截出的长度都是 $z$。若 $k-h\le z\le k+h$，去掉的是两个直角边都为 $(h+k-z)/2$ 的等腰直角三角形。若 $z\ge h+k$ 取 $u=0$。这三种情形正给出 $\Phi_{h,k}$。$s=0$ 时两端为零。定理 2 得证。

## 4　从长度回到实际映射

取 $R_s=A_D(P)/A_D(P)[-s]_w$。右正合性给出
$$
 L(D+S)\longrightarrow R_s\longrightarrow
           \operatorname{coker}\big(J[-s]_w\to J\big)\longrightarrow0.
                                                                     \tag{11}
$$
这是因为 $J$ 是 $A_D(P)$ 除以 $L(D+S)$ 的像，且 $A_D(P)[-s]_w$ 满射到 $J[-s]_w$。特别地，
$$
 \ell\big(\operatorname{im}(L(D+S)\to R_s)\big)
                    =\beta s\eta h-d_s(J).                          \tag{12}
$$
若 $0<s\le c(k-h)$，定理 2 两端相等。$\chi=1$ 时 (12) 为零，$\chi=0$ 时 (11) 的余核为零。这些对象均被 $s$ 消灭，长度结论在相应的局部范畴中给出真正的零像或满射。

取 $j=0,l=n,g=-1,U=F,h=1,k=2,D=0,s=b$ 即证明定理 1。这里等号 $s=c(k-h)$ 已包含在证明中。

**与 SAC I 的已有包含式的关系。** [2] 在 “Bounds for finite increments” 中有一条反向包含式（源码 wild:lower）。它直接处理零先验、常高度首窗、第二个条件在首窗闭包的指定平移附近有严格高度余量的情形。因此在适当缩短的常高度窗中已有类似的零像机制。本稿的条带论证利用正向消灭界，处理任意允许的先验和相等高度，并量化两个极端深度之间的缺失长度。

## 5　沿用前稿常高度窗时的结论

本节暂时换回 [1] 第 5 节的两个常高度 1 窗，时间分别为 $(0,a)$ 和 $(nb,nb+a)$，群标签为 $-1$ 和 $F$，先验为零。用 $J^{\rm old},A^{\rm old}$ 记原来的接触和目标丛，以免同 (2) 混淆。

**推论 3。** 若存在反例，令 $R^{\rm old}_b=A^{\rm old}/A^{\rm old}[-b]_w$，则
$$
 \frac{\ell(\operatorname{im}(L(S^{\rm old})\to R^{\rm old}_b))}
      {\ell(R^{\rm old}_b)}
                       \le \frac{1}{8\log2}=0.18033688\ldots .       \tag{13}
$$
因此独立证明像的长度比例严格大于右端，足以排除对应指标。若 (1) 成立，该比例等于 1。

**证明。** 按相对时间把两个窗同时切成有限个小段。记每一段的两个条件为 $P_i,S_i$。不同相对时间段在 $w$ 处没有局部接触。相同时间窗内没有非零整数倍 $b$ 的位移，零时因 3 不分歧也没有非平凡惯性作用。不同窗间唯一可能的位移是 $nb$，它保持相对时间。端点取零，不造成额外贡献。

在 $w$ 的局部范畴中，不相互接触的几段的联合商丛同构于单段商丛的直和。对两个条件 $U,V$，这是由交公式和正合列
$$
 0\to T/L(U+V)\to T/L(U)\oplus T/L(V)\to J_0(U,V)\to0               \tag{14}
$$
给出的，对有限个条件重复使用即可。对 $P_i$、$S_i$、$P_i+S_i$ 三组分别使用，再取 (14) 的末项，得 $J^{\rm old}$ 在 $w$ 处为各段接触的直和。截断长度可以相加。

相对时间子段 $(u,v)$ 上，式 (5) 中的常数可以取 $be^v$。高度矩形单位面积对应的局部长度为 $\beta b(e^v-e^u)/N$。照第 3 节证明，在命中时该段对 $d_b$ 的贡献至少为
$$
 \frac{\beta b}{N}(e^v-e^u)\Phi_{1,1}(e^{-v}).
$$
当时间分割网格趋于零，求和给
$$
 d_b(J^{\rm old})
 \ \ge\ \frac{\beta b}{N}\int_0^a e^t\left(e^{-t}-\frac{e^{-2t}}4\right)dt
 \ =\ \frac{\beta b}{N}\left(a-\frac18\right).
$$
目标长度为 $\beta ba/N$。代入 (12) 得 (13)。未命中时局部接触长度本来就为零。证毕。

## 6　在同一宽度和深度上逐步比较

本节回到 (2)，固定 $W=2$，先验为零。对每个 $0\le j\le n$ 取
$$
 h_j=2-3^{-j},\qquad s_*=\frac{2b}{3},\qquad
                         3^j b(h_{j+1}-h_j)=s_* .                  \tag{15}
$$
最后的等式用于 $j<n$。两相邻整层的总质量 $(h_j+h_{j+1})/2<2$。定义
$$
 A_j(U)=T(2)/L(P_j(U,h_j)),\qquad
 R_j(U)=A_j(U)/A_j(U)[-s_*]_w,\qquad R_j=R_j(G).
$$
单标签写作 $R_{j,g}$，其长度为 $\beta s_*\eta h_j$。以下对象均在同一圆分层上计算，不能把 $j$ 改变时的群换为模 $2^j$ 的群。

**定理 4（同一对象诱导的逐步满射）。** 有典范分解与满射
$$
 R_j\simeq\bigoplus_{g\in G}R_{j,g},\qquad
 R_n\xrightarrow{\pi_{n-1}}R_{n-1}\longrightarrow\cdots
                    \xrightarrow{\pi_0}R_0 .                       \tag{16}
$$
复合到 $R_{0,g}$ 的映射在 $R_{n,3^n g}$ 上满射，在其他每个直和项上为零。这个非零分量的目标与源的长度比为
$$
                      \frac{h_0}{h_n}=\frac1{2-3^{-n}}>\frac12 .    \tag{17}
$$

**证明。** 同一时间窗的不同标签之间没有 $w$ 处的接触。先用 (14) 分解 $A_j(G)$ 的局部对象，再截断，得到第一式。所有投影与从 $T(2)$ 出发的商映射相容。

给定 $g$，在第 4 节取第一条件 $P_j(g,h_j)$，第二条件 $P_{j+1}(3g,h_{j+1})$。由 (15) 正好达到零像判据的临界深度。所以 $T(2)\to R_{j,g}$ 消去 $L(P_{j+1}(3g,h_{j+1}))$，可通过 $A_{j+1}(3g)$ 分解。因目标被 $s_*$ 消灭，再由移位自然性，得到唯一的满射
$$
                       R_{j+1,3g}\longrightarrow R_{j,g}.
$$
$g\mapsto 3g$ 是置换，故对 $g$ 取直和即得 $\pi_j$。每一步与 $T(2)$ 的原商映射交换，复合后仍然如此。逐步取满射的复合，起点分量只能是 $3^n g$，长度比逐项相消即得 (17)。证毕。

**应用于短区间。** 记 $\Pi=\pi_0\pi_1\cdots\pi_{n-1}$，$F^c=G\setminus F$。定义
$$
       \Psi_n:\bigoplus_{z\in F^c} R_{n,z}
           \ \hookrightarrow R_n
           \ \xrightarrow{\Pi}\ R_0\longrightarrow R_{0,-1}.
                                                                    \tag{18}
$$
则 (1) 等价于 $\Psi_n\ne0$。这还是一个满射或零映射的二值判据。它与第 1 节使用不同的高度和深度。式 (18) 中只固定起始标签 $-1$、末层的短区间补集，以及每一步乘以 3 的规则。

**一次独立估计的尝试。** 仅用总长度，把末层短区间删去后，$\Pi$ 的像在整个 $R_0$ 中的余长度至多为 $\beta s_*\eta h_n |F|$。利用每一步的分量结构，可精确改成 $\beta s_*\eta h_0 |F|$。事实上被删掉的目标标签恰为 $3^{-n}F$，且并未删掉其他标签。这能保证绝大多数标签仍有满射，但无法判定 $-1$ 是否在被删掉的集合中。若把 (17) 误当成对 (18) 的正下界，就会漏掉删去整个唯一输入分量的情形。

同样，令 $\omega=1+Q/2$，把目标标签 $g$ 换为 $\omega g$，所有中间标签在模 $Q/2$ 下均不变，所有分量长度也相同。若 $3^n g\in F$，则 $3^n\omega g\notin F$。例如取 $g=3^{-n}$ 即可同时得到这两种情形。故只保留各步总长度及模 $Q/2$ 标签的判据不可能对任意目标成立。这个例子改变的是同一层上的目标标签，没有构造真实反例。

## 7　条带下界的有限维模型

在仅保留两条下降链、各小格的长度与子矩形的消灭上界时，不能把 (7) 中间区间的下界自动提高到上界。下面给出两个具体模型。它们说明这一组代数信息的限制，不断言 SAC 的实际对象一定实现其中某个极端。

取 $1\le m\le d$，考虑
$$
             V=\mathbb Q[x,y]/(x^m,y^d),\qquad
             K_{ij}=x^iy^j V .
$$
两条链分别由 $x^iV$ 和 $y^j V$ 构成。每个小格的商维数为 1。把时长 $q$ 的移位映射取为乘以 $(x+y)^q$，则任意宽高为 $u,v$ 的子矩形被 $u+v-1$ 步消灭，这是二项式定理。对整数 $q\ge0$ 有
$$
 \dim V/(x+y)^q V
     = \max_t\#\{(i,j):0\le i<m,\ 0\le j<d,\ t\le i+j<t+q\}.        \tag{19}
$$

**证明。** 记总次数为 $r$ 的齐次部分的维数为 $d_r$，区间外取 0。乘法从次数 $r$ 到 $r+q$ 的秩为 $\min(d_r,d_{r+q})$。为证此点，按 $x$ 的指数排列基，两个可用指数区间的左端点分别为 $\max(0,r-d+1)$ 和 $\max(0,r+q-d+1)$，其差 $c_0$ 在 $[0,q]$ 中。若两个空间均非零，取两边最靠左的 $p=\min(d_r,d_{r+q})$ 个基，子矩阵为
$$
                 \left(\binom{q}{c_0+i-j}\right)_{0\le i,j<p}.
$$
将矩阵元看作 $q$ 步中每步保持或上升 1，从高度 $j$ 到高度 $c_0+i$ 的路径数。行列式展开中，有相交的路径族在第一次交点交换两条路径的后段，符号相反，按固定次序解决同一步的并列即可。无交路径只能保持顺序，且所有路径都在前 $c_0$ 步上升就给出一族，故行列式为正。于是秩断言成立。

余维为 $\sum_r(d_r-d_{r+q})_+$。$d_r$ 先逐次增加，可能有平台，随后逐次减少，并关于中点对称。因此 $d_r-d_{r+q}$ 的正项集中在右侧。对这一尾段作差求和，得到居中的 $q$ 个相邻次数的维数和，也就是 (19)。$q=0$ 和 $q$ 超过全部层数的情况直接成立。按网格步长缩放，(19) 趋于 (7) 的条带面积。

若改为乘以 $y^q$，两条链、小格维数和前述消灭上界仍满足，余维则为 $m\min(q,d)$，对应 (7) 的上界。即使知道这些格与消灭界，在两个高度相等的中间深度也须谨慎使用等号。

## 8　可供进一步证明使用的具体目标

**允许自行选择先验。** 固定定理 1 的 $P,S$，任取满足 $\mu(D)<2-\mu(P)-\mu(S)$ 的有效水平先验。记
$$
       K_D=L(D+P)+L(D)[-b]_w\subset L(D).
$$
由移位正合性，$K_D$ 是 $L(D)$ 到 $A_D(P)/A_D(P)[-b]_w$ 的核。于是有更具体的等价式
$$
 \begin{aligned}
 \text{(1) 成立}
 &\ \Longleftrightarrow\
   \text{存在允许的 }D\text{ 使 }L(D+S)\not\subseteq K_D\\
 &\ \Longleftrightarrow\
   \text{对每个允许的 }D\text{ 都有 }L(D+S)\not\subseteq K_D .
 \end{aligned}                                                     \tag{20}
$$
两条方向来自同一二值判据，允许先验的集合包含零。若想通过截面延拓推进，只需为每个待处理的 $n$ 选择一个方便的 $D$，构造一个到 $L(D+S)$ 的态射，使其到 $L(D)/K_D$ 的复合非零。

**本次没有完成的步骤。** 只比较水平秩不能证明 (20)。因为 $L(D)[-b]_w$ 已具有与 $L(D)$ 相同的秩，$K_D$ 也具有满秩。只比较逐步映射的长度也有第 6 节的障碍。直接用位移测度去验证指定像非零，会再次要求验证 $[-3^n]_Q\notin F$。因此 (20) 的用途在于允许另外选择先验并只寻找非零见证。它尚未产生独立的非零见证，也未改变原问题的全指标距离下界。

## 9　复算及原文定位

配套 Waring_SAC_Fixed_Depth_Check.py 仅依赖 Python 标准库。所有判断均用整数、有理数或整数矩阵消元。在 Python 优化模式下运行，得到以下结果。

| 项目 | 范围及结果 |
|---|---|
| 两个有限维模型 | $1\le m\le d\le12$，1,170 组矩阵对中有 506 组给出不同余维 |
| 下降链与条带 | 60,151 次格子交条件、3,198 次独立面积计算，均一致 |
| 高度、时长、宽度 | $4\le n\le30$，核对 4,950 个层对、567 个原子位置 |
| 群标签 | $4\le n\le15$，遍历 32,760 个奇数标签，核对 458,736 步配对与低位重合 |

这些检验针对公式、有限维模型和标签运算。没有数值构造 SAC 范畴，也没有用程序证明 (20) 对全体指标成立。

### 参考资料

[1] 项目稿《华林取整问题中用两个非负测试函数比较最高导子层》，2026-12-28，第 5 节，Waring_SAC_Split_Phase_20261228.md。

[2] OpenAI, [Synthetic arithmetic cohomology I. Construction and Riemann–Roch](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/paper.pdf)，2026-12-25 预印本。本稿采用同一提交的 LaTeX 原文，以下给出实际用到的条目。

- [Displacement measures](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2152)，有限素位的原子、权重及 Frobenius 方向。
- [Local intersection multiplicities](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19625)，该节的系统假设、水平条件、先验及归一化。
- [Modification of a grade 与 Local contact](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19688)，秩、移位商长度和局部长度公式。
- [Bounds for finite increments](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L20463) 及 [Identification of the local shifts](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L20965)，原稿在零先验下的反向包含式及标量深度的局部解释。
- [Bounds in a chart 与 Local annihilation bounds](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21387)，子矩形的局部移位上界。其后 Pasting rectangles 的论证也使用了局部格包含关系。
- [移位与扭对象长度](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21680) 及 [Place decomposition of a contact](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21784)，截断长度与局部分量的正合性。
