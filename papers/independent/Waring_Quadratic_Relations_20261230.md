# 华林取整问题中的低高度二次关系与三次判别式

2026 年 12 月 30 日　研究续稿，待独立审阅

## 1　主要结论

记

```math
g=\log_2 3,\qquad \alpha=g-1,\qquad X_j=(3/2)^j,\qquad V_j=\lceil X_j\rceil .
```

按前稿 [1] 取

```math
b=\lfloor gn\rfloor+2,\quad d=b-n,\quad
 s=V_b/X_b,\quad t=V_n/X_n.
```

本文的原题失败条件为 `0<t-1<2^{-n}`。多项式高度 `H` 一律取整数系数的最大绝对值。除第 7 节的例子外，取 `n≥10000`。

33 项抽屉构造成立。一次关系的高度下界还能排除二次式的分解。将单项式压到六个后，剩下的核心问题是三次判别式在指定点上取平方值。

1. **原高度预算。** 若 `n` 失败，存在非零 `F(S,T)=A(S)+B(S)T+C(S)T²`，满足 `F(s,t)=F(0,0)=F(1,1)=0`，高度至多 `2^{0.558b}`，仅需 12 个单项式，`deg A≤4, deg B,deg C≤3`。在 `ℚ(S)[T]` 中，`F` 必为不可约二次式。

2. **更低次数。** 对同一 `b`，设 `G=gcd(2^dV_b,3^dV_n)`。若 `n` 失败，则有一条只用六个单项式的关系

```math
F=aS^2+cS+(eS+f)T+(hS+i)T^2,\qquad
 H(F)\le 2^{0.593b}G^{-1/4}. \tag{1}
```

它仍有上述三个零点，在 `ℚ(S)[T]` 中仍不可约。若 `G≥2^{0.132b}`，这一界也不超过 `2^{0.56b}`。小 `G` 时 (1) 允许比原提议更大的高度，原因是此时一次关系的下界也更高。

3. **判别式。** 式 (1) 给出至多三次的 `D=B²-4AC`。它在 `0,1,s` 处都取有理平方值，在 `s` 处非零，却不是 `ℚ(S)` 中的平方。第 5、6 节给出局部限制和重根情形的进一步降次。

4. **无条件对照。** 无需假设原题失败，对无穷多个真实指标，存在高度低于 `2^{0.56b}` 的二次关系，同时通过两个指定零点和 `D(s)` 平方检验，且在 `ℚ(S)[T]` 中不可约。该对照不要求 `t-1<2^{-n}`。

由此可以定位第一条设想的难点。若要从失败条件证明分解，就必须使用强于三个零点及已知系数高度的新信息。本文没有排除原题的孤立反例。

## 2　一次关系的精确下界与因子代价

令

```math
P=2^d V_b,\quad Q=3^d V_n,\quad G=(P,Q),\quad
 p=P/G,\quad q=Q/G .
```

于是 `s/t=p/q`。写 `r=v_3(V_b)`。当 `r<d` 时，`3∤ p`。

**引理 1。** 若 `r<d`，非平凡整数关系 `A(s)+tB(s)=0` 的高度至少为

```math
L=\min(2^n,p). \tag{2}
```

证明时同时去掉 `A,B` 的公共 `S` 幂，使常数项 `A_0,B_0` 不同时为零。由 `2^b∣ 2^b V_b` 和 `t=2^n V_n/3^n`，在 `ℤ[1/3]` 中归约模 `2^n` 得 `2^n∣ A_0`。若 `A_0=0`，将等式除以 `s`，得 `B_0 q/p∈ℤ[1/3]`。因 `(p,3q)=1`，有 `p∣ B_0`。这也处理了 `A` 或 `B` 单独为零的情形。

若 `n` 失败，写 `δ_b=V_b-X_b`，则

```math
0<|P-Q|<2^d,\qquad
 \frac{P-Q}{2^d}=\delta_b-X_b(t-1). \tag{3}
```

这是 [1] 定理 C 的转移式。事实上 `2X_n<2^d<4X_n`，故 `0<V_n<2^d`，等号 `P=Q` 不可能。又 `α b<n-1`，右侧两项均在 `(0,1)`。于是 `G<2^d`，且 `r<d`，否则 `3^d∣ P-Q`。同时 `p>V_b`，`2^n>V_b`，所以 `L>V_b`。

**引理 2。** 若 `F≠0` 的两个次数分别不超过 `10,2`，且 `F(s,t)=0`，`2^{38}H(F)<L`，则

- `F` 在 `ℚ(S)[T]` 中恰为不可约二次式。

- `C(s)≠0`，且 `D(s)=(B(s)+2C(s)t)²≠0`。

- `D` 在 `ℚ(S)` 中不是平方。

证明如下。由 Gauss 引理，若 `F` 对 `T` 可分解为一次因子，可以在 `ℤ[S,T]` 中分解，另允许只含 `S` 的因子。代入 `s,t` 后至少有一个因子为零。对每个整数因子 `J` 作代换 `S=Z, T=Z^{11}`，所有单项式次数互异，代换前后高度不变，乘积次数至多 32。故

```math
H(J)\le 2^{32}\cdot33H(F)<2^{38}H(F).
```

简证这一界。对一元多项式 `f=c∏(Z-z_i)` 置 `M(f)=∣c∣∏max(1,∣z_i∣)`。它可乘，非零整系数多项式的 `M` 至少为 1。根的对称式给出 `H(f)≤2^{deg f}M(f)`。又 `M(f)≤∑∣f_j∣`，可在半径 `R>1` 且无根的圆上取 `N` 个等分点。多项式值绝对值的几何平均为 `∣c∣∏ ∣R^N-z_i^N∣^{1/N}`，先令 `N→∞` 再令 `R↓1` 即得。用在代换后的乘积上即证因子界。

消失的因子若对 `T` 次数至多一次，就与引理 1 矛盾。若 `F` 本身次数不足二，直接用引理 1。又 `C(s)=0` 或 `B(s)+2C(s)t=0` 都会给出高度至多 `2H(F)` 的非平凡一次或零次关系。最终利用二次公式即得结论。该引理指的是对 `T` 的不可约性，允许原始整数多项式有只依赖 `S` 的公因子。

## 3　抽屉构造与高度核算

### 3.1　复算 33 项提议

取 `0≤ k≤10, 0≤ j≤2` 的 `S^kT^j`。用 `3^{10b+2n}` 清分母，各值的绝对值均小于 2。令 `H=2^{0.56b}`，每个系数在 `0,…,⌊ H⌋` 间变化。输入数超过 `H^{33}`，输出整数个数至多 `1+66H3^{10b+2n}`。因

```math
32\cdot0.56-10g-2>0.070,\quad gn<b ,
```

有碰撞。两向量相减给出所需非零关系，存在性不需要失败假设。模 `2^n` 归约得 `F(0,0)=0`。当 `n` 失败时，`∣s-1∣<2^{-α b}, ∣t-1∣<2^{-n}`，故

```math
|F(1,1)|=|F(1,1)-F(s,t)|
 \le 33\cdot32 H\,2^{-\alpha b}<1 ,
```

从而 `F(1,1)=0`。引理 2 说明任意这样的低高度非平凡关系都不可能分解出使该点消失的一次因子。

### 3.2　同时利用分母和分子

对 `m≥2`，用以下 `3m` 项

```math
S,\ldots,S^m,\qquad T,ST,\ldots,S^{m-1}T,\qquad
 T^2,ST^2,\ldots,S^{m-1}T^2 .
```

统一清分母 `D_m=3^{(m-1)b+2n}` 是可行的，因为 `b<2n`。若 `r<d`，清分母后每一项都有公共整数因子

```math
2^nG. \tag{4}
```

对 3 以外的素数，从 `s=2^nP/3^b, t=2^nQ/3^b` 及每项的正总次数立即得到。对 3 而言，`v_3(G)=r`。含 `s` 的项保留至少一个 `V_b`，不含 `s` 的项在清分母后仍有 `3^{(m-1)b}`。这证明 (4)。

下面各行均以向量作差构造关系。设高度预算为 `H`，若要求系数和为零，则选 `S` 作基准，将其余各单项式都换为该项减 `S`，变量数 `k=3m-1`。否则 `k=3m`。每个变量取 `0,…,⌊ H/k⌋`，作差后的最大系数不超过 `H`，包括基准项。若每项或每个差的绝对值至多 `32·2^{-w}`，则输出整数数目至多

```math
1+64 H\,2^{-w}D_m/(2^nG).
```

输入数大于 `(H/k)^k`。所以下式足够

```math
H^{k-1}>256 k^k\,2^{-w}D_m/(2^nG). \tag{5}
```

各行预算均大于 1，右侧的比例因子 `2^{-w}D_m/(2^nG)` 也大于 1。使用差时，上述单项式界可由 `s,t` 与 1 的距离、总次数至多 7 和几何级数直接得到。

| 用途 | `m` | `k` | `w` | `H` | `(log₂ D_m-n-w)/b` 上界 |
|---|---:|---:|---:|---|---|
| 原高度下的短关系，假设失败 | 4 | 12 | 0 | `2^{0.558b}` | `3g+2-0.6308` |
| 九项关系，假设失败 | 3 | 9 | 0 | `2^{0.568b}` | `2g+2-0.6308` |
| 六项关系，假设失败 | 2 | 5 | `α b` | `2^{0.593b}G^{-1/4}` | `3-1/g` |
| 真实点对照，`9∤ V_b` | 6 | 17 | `α n` | `2^{0.559b}` | `5g+1` |

前两行不预设系数和为零，按 3.1 节的实数论证得 `F(1,1)=0`。后两行直接令系数和为零。第四行只使用 `0<t-1<2^{-α n}`。由 `1.58496<g<1.58497` 和 `0.6308<n/b<0.63094`，四行左、右指数系数之差分别大于 `0.0138,0.0048,0.0029,0.0191`。这些差乘 `b` 后超过 `log₂(256k^k)`。第三行两侧的 `G^{-1}` 精确抵消。式 (5) 因此成立。

### 3.3　六项式仍低于一次关系的实际门槛

六项关系一行令 `γ=(log₂G)/b`，则 `0≤γ<d/b<0.3692`。由 (2)

```math
\frac{\log_2 L}{b}\ge
 \min(0.6308,\ g-0.63094-\gamma).
```

与 `0.593-γ/4` 比较，第一项的余量大于 `0.037`，第二项的余量大于 `0.08`。两者都足以支付 `2^{38}` 的因子代价。故引理 2 适用于 (1)。这一步需要保留 `G`，若只使用 `L>V_b` 就不足以覆盖整个参数范围。

## 4　无条件的真实点对照

若 `9∤ V_b`，则 `r≤1` 且 `G≤3V_n`。因 `2^d>V_n`，式 (2) 给出 `L>V_b/3`。故 3.2 节第四行适用引理 2。得到一条双次数不超过 `(6,2)`、高度至多 `2^{0.559b}`、通过 `(0,0),(1,1),(s,t)` 的关系，且对 `T` 不可约，`D(s)` 为非零有理平方。

这样的真实指标有无穷多个。假设从某处开始所有 `V_b` 都被 9 整除。相邻的选定指标相差 `h=1` 或 2。于是

```math
-3^h<2^hV_{b+h}-3^hV_b<2^h.
```

中间整数被 `3^h` 整除，故只能为零。迭代使一个固定的正整数 `V_b` 被任意高的 2 幂整除，矛盾。

这里保留的两个零点是原始 `F` 的零点。若在 `ℚ[S]` 上除去内容因子，不能无条件声称 `(1,1)` 仍在所余分支上。第 7 节另给出一条无内容因子的具体样本。此节也没有要求对照点满足失败才有的实数小量。

## 5　六项式的局部约束

以下假设失败，使用 3.2 节的六项关系。若 `F` 含因子 `S`，将其除去。此操作保留 `(1,1)` 和高度界。模 `2^n` 归约再次保证常数项为零。所得式仍可写成 (1) 的形状，且不含因子 `S`。继续以 `F` 称之。

### 5.1　原点不会成为判别式的重根

有

```math
\boxed{\quad i\ne0,\qquad (c,f)\ne(0,0).\quad} \tag{6}
```

若 `i=0`，将 `F(s,t)=0` 除以 `s`，除 `ft/s` 外其余项均在 `ℤ[1/3]` 中。因此 `p∣ f`，而 `∣f∣<p`，只能有 `f=0`，与已除去 `S` 因子矛盾。

若 `c=f=0`，除以 `s²` 并乘 `p²`，得到

```math
ap^2+epq+iq^2+h s q^2=0 .
```

由于 `s=2^nGp/3^b` 且 `3∤ p`，在 `ℤ[1/3]` 中模 `p` 归约得 `p∣ i`，再次矛盾。

写出判别式

```math
D(S)=-4ah S^3+(e^2-4ch-4ai)S^2
           +(2ef-4ci)S+f^2 . \tag{7}
```

若 `D(0)=0`，则 `f=0`，由 (6) 得 `D'(0)=-4ci≠0`。因此 0 即使是根，也只能是单根。另外

```math
D(1)=(e+f+2h+2i)^2,\qquad
 D(s)=(es+f+2(hs+i)t)^2\ne0 .
```

在 2 进处将原式模 `2^b` 归约，利用 `2n>b`，还得到

```math
2^{\max(0,d-v_2(V_n))}\mid f . \tag{8}
```

### 5.2　3 进处的最高两项

现在额外假设 `3∤ V_n`，这包括最小反例。令 `B_*=b-r>n`。在 3 进处 `s,t` 的赋值分别为 `-B_*,-n`。若 `h≠0`，则 `v_3(h)<n`，因为 `∣h∣≤ 2^{0.593b}<3^n`。从而 `hst²` 的赋值严格小于 `-B_*-n`。除 `as²` 外，其余项的赋值都至少为 `-B_*-n`。最小赋值必须至少出现两次，故

```math
\boxed{\qquad h\ne0\ \Longrightarrow\
 a\ne0,\qquad v_3(h)-v_3(a)=2n-b+r .\qquad} \tag{9}
```

若 `h=0`，同理 `3^{d-r}∣ a`。若又有 `a=0`，则 `3^{d-r}∣ e`。因此在本原分支中，`h≠0` 就可以确定判别式确为三次，且其首项系数满足

```math
v_3(-4ah)=2v_3(a)+2n-b+r .
```

## 6　平方条件还剩哪些情形

由引理 2，`D` 非常数。否则 `D(s)` 是非零有理平方，将使 `D` 成为常数平方。通过 (7) 可将剩余情况分为三类。

**第一类，次数至多二。** 保留原方向和高度条件时，解 `Y²=D(S)` 可用经过 `(0,f)` 的直线 `Y=f+zS` 参数化。若 `D=f²+D_1S+D_2S²`，则

```math
s=\frac{D_1-2fz}{z^2-D_2},\qquad
 z=\frac{es+f+2(hs+i)t-f}{s}.
```

分母不可能为零，否则分子也为零，迫使 `D=(f+zS)²`。该参数式本身不排除有理点。

**第二类，三次且有重根。** 由于特征为零且次数为三，重根必为有理数。取对应的本原整数一次式 `W`。由 Gauss 引理

```math
D=W^2 L_1,\qquad L_1(S)=k^2+\lambda S,\qquad
 k,\lambda\in\mathbb Z,\quad\lambda\ne0 . \tag{10}
```

常数项这样写是因为 `W(0)≠0`，`L_1(0)=f²/W(0)²` 是整数和有理平方。若 `W(1)≠0`，同理 `k²+λ` 也是整数平方。因 `D(s)≠0`，`W(s)≠0`，故

```math
Y^2=k^2+\lambda s,\qquad Y\in\mathbb Q .
```

此处还能得到有效的高度限制。令 `J=3^{⌊(b-r)/2⌋}`，`M=max(k²,∣λ∣)`。既约 `s` 的分母为 `3^{b-r}`，故 `N=JY` 是整数。于是

```math
(N-kJ)(N+kJ)=\lambda\,2^b V_b J^2/3^b .
```

若 `k≠0`，两因子均非零，较小的 2 进赋值至多为 `1+v_2(k)`，因为差为 `2kJ`。较大者至少为 `b+v_2(V_b)+v_2(λ)-1-v_2(k)`。另一方面，`1<s<2` 给出 `∣N∣+∣k∣J<3J√ M`。再用 `2^{v_2(k)}≤√ M`，得到

```math
\boxed{\quad M>\frac{2^{b+v_2(V_b)+v_2(\lambda)}}{6J}
 \ge \frac{2^{(1-g/2)b}}{6}.\quad} \tag{11}
```

若 `k=0`，则 `λ>0`，且对每个素数 `ℓ>3`，`v_ℓ(λ)` 与 `v_ℓ(V_b)` 同奇偶。这是由 `λ 2^b V_b/3^b` 必为有理平方直接得到的。此分支不套用 (11)。

**第三类，三次且无重根。** 曲线 `Y²=D(S)` 的光滑射影模型是带有无穷远有理点的椭圆曲线 [2]。原关系提供横坐标 `0,1,s` 的三个有理点。已知的是这些点的横坐标形式和 (8)、(9) 的局部限制，尚未得到足以排除指定点的有效不等式。这里的曲线随 `n` 和抽屉原理所得系数变化。

## 7　可直接复算的无重根样本

取 `n=14, b=24`，实际 `V_n=292, V_b=16835`。于是

```math
s=\frac{282444431360}{282429536481},\qquad
 t=\frac{4784128}{4782969}.
```

在要求系数和为零的整数格中约简，得到

```math
\begin{aligned}
 F(S,T)={}&-2877S^2+3253S+(3522S-3840)T\\
           &+(972S-1030)T^2 .
 \end{aligned}
```

手工代入或用配套脚本可核验 `F(s,t)=F(0,0)=F(1,1)=0`，且 `H=3840<2^{0.56b}`。它没有只依赖 `S` 的非恒定因子，因为两个一次式 `B,C` 不成比例。判别式为

```math
D(S)=11185776S^3-12096420S^2-13646600S+14745600 .
```

其三次多项式判别式为 `906355495830441852478080000≠0`，并且

```math
D(0)=3840^2,\qquad D(1)=434^2,\qquad
 D(s)=\left(\frac{2411185907372698880}{5559060566555523}\right)^2 .
```

由奇数次知 `D` 不是有理函数平方。式 (8)、(9) 的整除和赋值关系也直接成立。

此样本用于辨别局部推论的边界。它小于大指标起点，`2^{14}(t-1)=18989056/4782969>1`，而 `P-Q=-3268` 的绝对值超过 `2^{10}`。它没有满足反例假设。第 4 节的无穷族解决了仅靠小样本无法说明大指标的问题，但未断言那个无穷族都给出无重根三次式。

## 8　下一步与核验范围

最值得保留的附加条件是有符号余数 `P-Q`，以及它和

```math
Y_s=es+f+2(hs+i)t
```

对应同一个点的事实。消去 `t` 时只保留 `Y_s²=D(s)` 会丢失根的选择。由 `s-t=2^n(P-Q)/3^b` 可多保留一式

```math
3^b\big[(es+f)+2(hs+i)s-Y_s\big]
 =2^{n+1}(hs+i)(P-Q). \tag{12}
```

它是精确恒等式，尚无独立的下界。下一步可以先问能否同时控制 (12) 的符号、`0<t-1<2^{-n}` 和第 5 节的赋值。即使排除所有重根情形，仍须分别处理低次和光滑三次分支。

配套程序 Waring_Quadratic_Relations_Check.py 用 Python 标准库核对抽屉预算、因子高度余量、清分母整除、样本和若干恒等式。有限核验不承担从样本向大指标的外推。本文没有证明原猜想，也没有产生新的全指标有效距离底数。

### 参考

1. 项目稿 Waring_Dyadic_Product_20261230.md，《华林取整问题中真实商的移位余数乘积与强制命中》，定理 B、C。

2. A. V. Sutherland, [18.783 Elliptic Curves, Lecture 1](https://math.mit.edu/classes/18.783/2022/LectureNotes1.pdf)，光滑三次曲线的亏格和椭圆曲线定义。

## 附录　Python 精确核验

可复制以下代码，使用 Python 3.9 或更高版本运行。只依赖标准库。

```python
"""Exact checks for Waring_Quadratic_Relations_20261230.md (Python 3.9+).
This verifies the constants and identities, not the Waring conjecture.
"""
from fractions import Fraction as F
from math import gcd
from random import Random


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def vp(x, p):
    if x == 0:
        raise ValueError("zero valuation")
    count = 0
    while x % p == 0:
        count += 1
        x //= p
    return count


def margins():
    N = 10000
    g0, g1 = F("1.58496"), F("1.58497")
    require(2**158496 < 3**100000 < 2**158497, "log2(3)")
    beta0, beta1 = F(".6308"), F(".63094")
    require(1/(g1+F(2,N))>beta0 and 1/g0<beta1, "n/b")
    require((g1-1)*(g1+F(2,N))<1-F(1,N), "V_b<2^n")
    # User's 33 monomials. Compare 2^(32*.56 b) with
    # 1024 * 3^(10 b + 2 n).
    require((32*F(".56")-10*g1-2)*N>10, "33 terms")
    # Box on m groups of 3 monomials, omitting the constant.
    # Number of variables is 3m, or 3m-1 with the sum-zero condition.
    # H=floor(2^(h*b) G^(-1/(r-1))); per-coordinate box floor(H/r).
    # To avoid even one bit of rounding loss, take box
    # floor(2^(h*b) G^(-1/(r-1))/r) directly.
    cases = [(4,12,F(".558"),3*g1+2-beta0),
             (3,9,F(".568"),2*g1+2-beta0),
             (2,5,F(".593"),3-1/g1),
             (6,17,F(".559"),5*g1+1)]
    for m,r,h,cost in cases:
        # range at most 2^8 R times the cost factor, rounding included
        budget = (r-1)*h-cost
        bits = (256*r**r).bit_length()
        require(budget*N > bits, "box margin")
        print("m =",m,"slack per b >",budget,"bits needed",bits)
    require(F(".593")-F(".3692")/4>0, "positive H")
    require(beta0-F(".593")>F(".037"), "first adaptive gap")
    require(g0-beta1-F(".593")-F(3,4)*(1-beta0)>F(".08"),"second adaptive gap")
    require((g0-1-F(".568"))*N>42, "factor margin, both cases")
    require(F(".593")-F(".132")/4==F(".56"),"overlap")
    require(F(".593")<beta0 and g0*beta0>F(".99"),"valuation comparison")
    require(F(".559")<F(".56") and 2**32*33<2**38,"factor size")


def data(n):
    b = (3**n).bit_length()+1
    v, w = 3**n//2**n+1, 3**b//2**b+1
    return b, v, w, F(w*2**b,3**b), F(v*2**n,3**n)


def coeffs(a,c,e,f,h,i):
    return (f*f, 2*e*f-4*c*i, e*e-4*(a*i+c*h), -4*a*h)


def disc(k):
    d,c,b,a = k
    return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def poly(k,z):
    return sum(a*z**j for j,a in enumerate(k))


def witness():
    n=14
    b,v,w,s,t=data(n)
    a,c,e,f,h,i=-2877,3253,3522,-3840,972,-1030
    A,B,C=a*s*s+c*s,e*s+f,h*s+i
    require((b,v,w)==(24,292,16835), "indices")
    require(3840**25<2**(14*b),"height")
    require(t-1>F(1,2**n), "not a counterexample")
    require(2**(b-n)*w-3**(b-n)*v==-3268, "large residual")
    require(a+c+e+f+h+i==0 and A+B*t+C*t*t==0,"three points")
    require(e*i != f*h, "primitive over Q[S]")
    require((2**n*v*f) % 2**b==0, "2-adic divisibility")
    k=coeffs(a,c,e,f,h,i)
    require(k==(14745600,-13646600,-12096420,11185776), "cubic")
    require(disc(k)==906355495830441852478080000, "separability")
    y=B+2*C*t
    require(poly(k,0)==3840**2 and poly(k,1)==434**2,"endpoints")
    require(y!=0 and poly(k,s)==y*y, "third square")
    require(3**b*(B+2*C*s-y)==2**(n+1)*C*(-3268), "signed identity")
    require(vp(h,3)-vp(a,3)==2*n-b+vp(w,3), "3-adic balance")
    print("n=14: D(s) = (%s)^2, cubic discriminant = %d"%(y,disc(k)))


def identities():
    rng=Random(45631)
    count=0
    for n in range(4,204):
        b,v,w,s,t=data(n)
        d=b-n
        P,Q=2**d*w,3**d*v
        g=gcd(P,Q)
        require(s/t==F(P,Q),"ratio")
        require((s-t)*3**b==2**n*(P-Q),"signed difference")
        r=vp(w,3)
        if r<d:
            require(gcd(P//g,3)==1, "3-unit numerator")
            for m in (2,4,6):
                D=3**((m-1)*b+2*n)
                for j in range(3):
                    for k in (range(1,m+1) if j==0 else range(m)):
                        z=D*s**k*t**j/(2**n*g)
                        require(z.denominator==1,"common divisor")
                        count+=1
        for _ in range(4):
            a,c,e,f,h,i=[rng.randint(-16,16) for _ in range(6)]
            A,B,C=a*s*s+c*s,e*s+f,h*s+i
            require(poly(coeffs(a,c,e,f,h,i),s)==
                    (B+2*C*t)**2-4*C*(A+B*t+C*t*t),"identity")
    print(count,"cleared monomials and 800 discriminant identities verified")
    # Artificial square factors for the repeated-root criterion.
    for _ in range(200):
        x,y,z,w=[rng.randint(1,30) for _ in range(4)]
        L=[z*z,w*w-z*z]
        if L[1]==0:
            L[1]=1-z*z if z>1 else 3
        k=[x*x*L[0],2*x*y*L[0]+x*x*L[1],y*y*L[0]+2*x*y*L[1],y*y*L[1]]
        require(disc(k)==0 and poly(k,0)==(x*z)**2, "repeated root")
        u=F(5,11)
        require(poly(k,u)==(x+y*u)**2*poly(L,u),"linear remainder")
    print("200 repeated-root identities verified")

    for n in range(10,110):
        b,v,w,s,t=data(n)
        j=3**(vp(s.denominator,3)//2)
        k=rng.randint(1,10000)
        N=k*j+s.numerator
        lam=(F(N,j)**2-k*k)/s
        require(lam.denominator==1, "integral slope")
        lam=lam.numerator
        require(vp(N-k*j,2)+vp(N+k*j,2)==b+vp(w,2)+vp(lam,2),
                "two valuations")
        require(6*j*max(k*k,abs(lam))>2**(b+vp(w,2)+vp(lam,2)),
                "linear factor height")
    print("100 synthetic linear-factor checks verified")

if __name__=="__main__":
    margins()
    witness()
    identities()
```
