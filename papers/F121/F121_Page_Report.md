**华林取整问题　研究续稿 F121　｜　v37　　2026 年 12 月 22 日**

**原命题仍未证明。** 本轮直接限制整数反例的误差，并把完整前驱段的联合分母上界从二次降至线性。还得到一族能在分母条件下达到线性量级的指标。它们没有通过实数误差检验的保证。

[距离与跨度增订稿](./F121_Page_Distance_Supplement.md) 给出积分引理、29 段参数、15 组指数检验和可复制的整数程序。本文第 4 至 9 节依赖 F120 的初筛定义及旧证书，末附独立的结构核验程序。所有有限小数按精确有理数理解，ln 表示自然对数。

# 1　真正限制整数误差的素数

对 n ≥ 2，问题是下面的取整恒等式是否一直成立。称不成立的指标为失败。设 xₙ = (3/2)ⁿ，Yₙ = ⌈xₙ⌉，δₙ = Yₙ − xₙ，Lₙ = (3/4)ⁿ。为区别二进阶和误差整数，分别记 a = v₂(Yₙ)，A = 2ⁿYₙ − 3ⁿ。

```math
\left\lfloor\frac{3^n-1}{2^n-1}\right\rfloor=\lfloor x_n\rfloor,
\qquad n\text{ fails}\ \Longleftrightarrow\
0<A<x_n\ \Longleftrightarrow\ 0<\delta_n<L_n.
```

沿用 F119 扫描至 2 147 483 747 的记录。设 H = 2³¹ + 100，Mⱼ = ⌊j/3⌋−1，M = Mₙ。任何最小反例都有 n ≥ H，M ≥ 715 827 915，且 3 不整除 Yₙ。否则 (2/3)Yₙ 是整数，它与 xₙ₋₁ 的差除以 Lₙ₋₁ 后只有原归一化误差的一半，产生更早的失败。

**命题 1**　对任一失败 n ≥ H，定义下列各积。每项仅计互异素数，空积为 1。

```math
\begin{aligned}
P_i(l,u)&=\prod_{\substack{l\cdot n<p\le u\cdot n\\p\mid A+3^{n-2i}}}p,\qquad p\ \text{prime},\\
P&=P_1(.326,.648)P_2(.218,.315),\\
P'&=P_1(.331,.648)P_2(.221,.315),\\
R&=P_1(.346,.648),\\
t&=\min(a,\lceil.00334n\rceil),\\
t'&=\min(a,\lceil.01834n\rceil).
\end{aligned}
```

由增订稿式 (1) 得

```math
x_n>A>4\max\left\{\begin{aligned}
&P(1.16140030)^{n+t},\\
&P'(1.16140030)^{n+t'},\\
&R(1.16)^n(5/3)^a
\end{aligned}\right\}.
```

关键在于整除性作用在两个不同时为零的整数评价上。第一段素数的小商给出积分比 1/9，第二段给出 1/81。若相应的 A+3ⁿ⁻² 或 A+3ⁿ⁻⁴ 被 p 整除，两行同时为零模 p。于是非零行的绝对值至少为整组素数的乘积。该论证在端点分母等于 1 时仍然有效。

# 2　从误差指数反推二进阶

令 σ = −ln δₙ /M，σ_D = σ + (ln D)/M，D 取 P、P′ 或 R。由于 R 整除 P′ 且 P′ 整除 P，得到

```math
\begin{aligned}
3\ln(4/3)&<\sigma\le\sigma_R\le\sigma_{P'}\le\sigma_P,\\
\sigma_P+(t/M)\ln(1.16140030)&<1.63056225,\\
\sigma_{P'}+(t'/M)\ln(1.16140030)&<1.63056225,\\
\sigma_R+(a/M)\ln(5/3)&<1.63418154 .
\end{aligned}
```

这里用到 3M+3 ≤ n ≤ 3M+5。两个截断范围各有用处。若新增区间没有贡献素数，第二式能多利用一段二进阶。若 P/P′ 很大，第一式会更强。

**门槛表**　每一对列独立使用。只要 σ_R 即 σ 加 (ln R)/M 达到左列门槛，a/n 就严格小于相邻右列数值。

| σ_R 至少 | a/n 小于 | σ_R 至少 | a/n 小于 |
|---:|---:|---:|---:|
| 1.1608 | .22125 | 1.55 | .0283 |
| 1.20 | .2155 | 1.60 | .0116 |
| 1.25 | .20625 | 1.62 | .0055 |
| 1.30 | .19925 | 1.625 | .0038 |
| 1.35 | .17125 | 1.627 | .0031 |
| 1.40 | .144 | 1.628 | .0027 |
| 1.45 | .11825 | 1.629 | .0023 |
| 1.50 | .0735 | 1.630 | .001253 |

**证明**　对门槛 s 和界 r，若 σ_R ≥ s 且 a ≥ rn，便有 δₙ ≤ R exp(−sM)。将增订稿式 (2) 中的 D 取为 R，c 取为 1+r，并取下式中的底数。由于 τ ≥ c，只需检查两项在 τ = c 处均为负且留有常数余量。增订稿程序的末 15 行参数完成前 15 组检查。

```math
b_0=2\exp\left(-\frac{s}{3+5/715827915}\right).
```

最后一组直接由 σ_P 的不等式及 M < n/3 得到，(1.63056225−1.630)/(3 ln(1.16140030)) < .001253，且 .001253 < .00334。例如 σ ≥ 1.381 且 ln R ≥ .04n 时，σ_R > 1.501，故 a < .0735n。

# 3　素数积还需要多大

从命题 1 得到失败的必要条件

```math
\ln P<.255839n,\qquad
\sigma\ge1.5\ \Longrightarrow\ \ln P<.043522n .
```

按 F120 第 6 节的素数估计，P 的两个区间中全部素数的对数和超过 .41893n。因此失败时，未满足相应整除条件的素数对数和超过 .16309n。这个差额给出了下一步需要解释的算术限制。若能在最小反例假设下推出 ln P ≥ .25584n，就能排除它们。目前连 P > 1 都没有统一证明。单看这两个同余区间，可以让一个任意整数成为所有区间素数的倍数，使 P = 1。这样的整数没有同时满足真实 A 的大小和二进条件的保证。

跨度需要另一组素数。由增订稿定理 1，对任意从 n 开始的连续失败段，定义 Bₙ 后有

```math
\begin{aligned}
B_n&=P_1(.337,.672)P_2(.228,.272),\\
s+\tfrac12\log_2 B_n&<.19989978n .
\end{aligned}
```

例如 log₂ Bₙ ≥ .1n 时，s < .14989978n。P 和 Bₙ 的素数区间重叠，不能直接相乘。取空积下界 1 仍有全指标跨度 s < .19989978n。独立的双侧距离界为所有 n ≥ 5 时 ‖xₙ‖ > .58070015ⁿ。

# 4　为什么后方禁区不足以排除单项失败

令 ξ = δₙ/Lₙ，假设 n 失败。由相邻失败必有 2Yᵢ₊₁ = 3Yᵢ，且只要 2ᵈ 整除 Yₙ 并且 2ᵈξ < 1，前 d 步就全部失败。因此真实的最大连续跨度恰为

```math
s_{\max}=\min\{a,\ \lceil\log_2(1/\xi)\rceil-1\}.
```

对初筛也能分开这两个原因。沿用 F120 第 7 节的命中判据。指标 i 命中必有唯一网格点 yᵢ，既约分母 q 为奇数，ln q < .10877Mᵢ，且 −εᵢ < yᵢ−xᵢ < Lᵢ+εᵢ，其中 εᵢ = exp(−1.61189Mᵢ) < Lᵢ/2。反向，任一网格点只要差落在 [0,Lᵢ] 就足以命中。

取 1 ≤ d ≤ .22149n。若 i = n+d 命中，写 yᵢ = p/q，则

```math
|3^d qY_n-2^d p|<5q3^d L_n<1 .
```

末步因为 ln(4/3)−.22149 ln3−1.22149·.10877/3 > .000063。左边为整数，故 yᵢ = (3/2)ᵈYₙ。由奇分母得 d ≤ a，且 2ᵈξ < 1+εᵢ/Lᵢ。反过来，d ≤ a 且 2ᵈξ ≤ 1 时，该点本身为整数，必然命中。只剩 1 < 2ᵈξ < 1.5 之间至多一个边界指标。

特别地，若 Yₙ 是奇数，即使 ξ 极小，整个上述后方区间也没有命中。把观察到的空段直接倒推为 ξ 的下界，会漏掉二进整除条件。若它还是最小反例，则 3 也不整除 Yₙ，奇数端点判据在此没有可回推的 3 因子。

# 5　联合分母从二次降至线性

**命题 2**　设 n ≥ H。若下列全部前驱 n−h 都命中，则由 F120 第 7 至 13 节，有唯一既约正分数 Y∗ = P∗/Q，使得

```math
\begin{aligned}
h_0&=\left\lfloor479n/15479-16\right\rfloor,\\
y_{n-h}&=(2/3)^hY^*,\qquad 1\le h\le h_0 .
\end{aligned}
```

不要求 n 本身命中。F120 已证 v₂(Q) ≤ 1，Q 中与 6 互素的部分整除固定整数 W∗，且 ln W∗ < 216。这里将剩余三进部分的上界改进为

```math
v_3(Q)\le14+\lfloor\log_3(2M)\rfloor,\qquad
Q\le 2\cdot3^{14}(2M)W_* .
```

**证明**　对前驱 t = n−h，令 m = Mₜ，b = ⌊.443m⌋，d = ⌊.557m⌋，N = m+b+d。使用增订稿第 2 节 J = m 的 Fᵢ、Qᵢ。Fᵢ 即 F120 记作 Eᵢ 的整数。G∗ 取 F120 第 7 节的双进位乘积，入选的素数幂在 (2m/3201,2m] 中，故 gₘ = v₃(G∗) ≤ 8。

记网格分母为 3 的 rₜ 次幂乘 Uₘ，其中 Uₘ 与 6 互素。按 F120 第一列的定义，以下 B(m) 仅用于前驱网格，与跨度中的 Bₙ 无关。

```math
\begin{aligned}
w_m&=\min(v_3(F_0),2+v_3(F_1)),\\
B(m)&=t+r_t=2(m+d)-\lceil.0182m\rceil+w_m-g_m,\\
C_n&=\min_{1\le h\le h_0}(r_{n-h}-h)
=\min_{1\le h\le h_0} B(M_{n-h})-n.
\end{aligned}
```

由 B(m) ≥ 3.0958m−11 及 h₀ 的取法，Cₙ ≥ 0。若 3 整除 Q，回推 h 步后分母的三进阶恰为 h+v₃(Q)，故 v₃(Q) ≤ Cₙ。只考察网格归属时，端点的纯 3 幂分母 3ᵉ 可用当且仅当 0 ≤ e ≤ Cₙ。e = 0 时回推后的分母总整除 3ʰ。

# 6　每个双进位层都必须扣一次

令 cₗ 为 3ˡ 层的进位数。行列式的精确三进阶由阶乘给出。

```math
\begin{aligned}
c_l&=\lfloor N/3^l\rfloor-\lfloor m/3^l\rfloor
-\lfloor b/3^l\rfloor-\lfloor d/3^l\rfloor,\\
v_3(F_0Q_1-9F_1Q_0)&=\sum_{l\ge1} c_l .
\end{aligned}
```

每个 cₗ = 2 的层都会给 Q₀ 和 Q₁ 各贡献一个 3，包括未被 G∗ 选到的层。具体地，在 Qᵢ 的第 j 项中，两个二项式对应于把 m−1+i 拆成 j 和 m−1+i−j，再分别加上 b 和 d。若两处都无进位，三分量余数和至多为 2·3ˡ−1，与双进位矛盾。逐层相加后，两项有相同的公共因子。于是

```math
\begin{aligned}
w_m+\#\{l:c_l=2\}&\le\sum c_l,\\
w_m&\le\#\{l:c_l>0\}\le\lfloor\log_3(2m)\rfloor .
\end{aligned}
```

这一步把原先每层最多计两次的上界压到每层最多一次。取 t₀ = n−h₀ = ⌈15000n/15479⌉+16，m₀ = Mₜ₀。由 3.0958m₀−n < 14·3.0958/3 < 15 得

```math
C_n\le B(m_0)-n<15+\lfloor\log_3(2M)\rfloor .
```

Cₙ 为整数，故上界常数可取 14。与 F120 的 W∗ 界合并即证命题 2。

# 7　只看分母时，线性量级确实可达

**命题 3**　对任意整数 k ≥ 20，取

```math
m_0=(3^k+1)/2,\qquad
n=\left\lfloor(3m_0-13)\frac{15479}{15000}\right\rfloor .
```

则 3 的 Cₙ 次幂至少为 3ᵏ⁻⁴，进而大于 n/126。这里证明的是全部前驱网格都容许这个分母。没有断言存在通过误差窗口的轨道。

**证明**　由向下取整定义，t₀ = 3m₀+3。任一前驱尺度都可写为 m = m₀+r，r ≥ 0。于是 N+i = 3ᵏ+u，0 ≤ u ≤ 2r+2。展开得

```math
F_i=\sum_{j=0}^b(-9)^j\binom{m-1+i+j}{j}
\binom{N+i}{b-j}.
```

若最后一个二项式在某层 8+r+j ≤ l ≤ k 无进位，则 b−j 除以 3ˡ 的余数 ν 至多为 u。写 e = 443m−1000b，0 ≤ e ≤ 999，代入 m 的取法得到

```math
3^l\mid443(1+2r)-2e-2000(j+\nu).
```

右侧是非零奇数，绝对值不超过 6441+4886r+2000j < 3⁸⁺ʳ⁺ʲ，矛盾。因此这些层全部进位。再加 9ʲ 的贡献可知每项的三进阶至少为 k−7−r，层区间为空时也成立。故 wₘ ≥ k−7−r。

```math
\begin{aligned}
B(m)-n&\ge13\cdot15479/15000+3.0958r-3\\
&\quad+k-7-r-8>k-5 .
\end{aligned}
```

取最小值得 Cₙ ≥ k−4。又 n < 1.5479·3ᵏ，且 81·1.5479 < 126，命题得证。因而仅靠这些网格的分母条件，不能对所有 n 得到次线性的统一上界。

# 8　两个尺度不能同时有小分母例外

假设 n 是最小反例，1.1608 < σ < 1.632。置 T = σM/(3 ln(4/3))。两组尺度依次为 M 和 ⌊.88M⌋，都在同一指标 n 上评价。各组按第 5 节取 m、b、d、Fᵢ、Qᵢ、G∗。记 s₀ = b+d+1，Hᵢ = min(n,2(m+d+i))。定义整数行

```math
\begin{aligned}
u_i&=(-1)^{s_0}2^{n-3s_0}3^{2(m+d+i)-H_i}F_i/G_*,\\
v_i&=3^{n-H_i}Q_i/G_*,\qquad Z_i=u_iY_n+v_i .
\end{aligned}
```

这里 n ≥ 3s₀。第二尺度有 2(m+d+i) < n，因此需在第二列保留 3 幂。对组号 l = 0,1，允许分别取非零整数对 (rₗ,hₗ) 和非负整数 jₗ。用该组两行 (uᵢ,Zᵢ) 有理线性表示下列目标，系数的最小正公分母记为 Dₗ。

```math
(r_l,2^{-j_l}h_l),\qquad
\max(|r_l|,|h_l|)\le(3e^{\sigma M-j_l\ln2})^{.18}.
```

**命题 4**　若 |j₀−j₁| ≤ .20M，则不可能同时有 D₀ 和 D₁ 均不超过 exp(.0144T)。两组整数对可以不同。若原组满足小分母界，在第二组表示完全相同的目标时，必有 ln D₁ > .3625M。

# 9　先用共同根判共线，再用不同根排除

对 M+4 < p ≤ 1.76M−4 的素数，两组的三个分量小商均为零，故共同根 β = 8xₙ/9。由 F120 第 16 节及本稿的列归一化，uᵢβ+vᵢ 同余于零，清分母得到

```math
D_l\left(2^{-j_l}h_l-r_l(Y_n-\beta)\right)\equiv0\pmod p.
```

该批素数的对数和大于 .7598M。若 rₗ = 0，则 Dₗhₗ 是非零倍数，与高度界矛盾。假设两组同时有小分母，置 J = max(j₀,j₁)。由上式可知上述素数积整除

```math
D_0D_1(2^{J-j_1}r_0h_1-2^{J-j_0}r_1h_0).
```

若该整数非零，其绝对值取自然对数再除以 M，利用较小的 j 非负，至多为

```math
2\left(.18(1.632+\ln3/M)+\frac{.0144\cdot1.632}{3\ln(4/3)}\right)
+.82\cdot.20\ln2+\frac{\ln2}{M}<.756.
```

因此行列式为零。在下节两组根不同的素数上，把各组同余交叉相减，利用刚证的共线性，得不同根素数积 K 整除 D₀D₁r₀r₁。这个推论也允许素数整除分母。原组的第一列给出 v₃(D₀r₀) ln3 > .12524M，因为 2(M+d)−n ≥ .114M−7。第二组则给出 v₂(D₁r₁) ≥ .36M。三批因子互素，因而

```math
\ln|D_0D_1r_0r_1|/M>.30878+.12524+.36\ln2>.68355 .
```

高度与分母上限却给出小于 .642，矛盾。若两组使用同一目标，直接相减可得 K 整除 D₀D₁r₀，无需假定第二组分母小。扣除 ln|D₀r₀|/M < .320991，便得 ln D₁/M > .3625。

# 10　十二个不同根区间的核验

在 [7/40,2] 内按 p/M 切分。对 (1,.443,.557) 和它的 .88 倍，把各分量及其和分别除以 1 至 24，取全部落在区间内的分点。每段两端在 p 的尺度各缩进 4，足以抵消 m、b、d 的取整及两行指标偏差。只保留两组都是单进位的段。

每组令 (j,u,v,h) 为三个分量及总和相对该素数的整商。单进位时 h = j+u+v+1。分别用 h! 乘从 0 至 9 和从 0 至 1 的低次积分，所得整数记作两对 (A,B)、(C,D)。被积函数为 zʲ(1−z)ᵘ(9−z)ᵛ。若 A、C、AD−BC 模 p 全部非零，两组根就不同。程序对三个非零整数各自除尽 2 至 192 的因子，检验剩余绝对值均小于 (7/40)·715827915。

对每个保留的区间 (l,u)，按 F120 第 6 节逐段扣除端点及素数误差。记 M∗ = 715827915，所得 ln K/M 的下界为

```math
\sum\left[u-l-\frac{8}{M_*}
-\max\left(1.95\sqrt{u/M_*},4\cdot10^{-8}u\right)\right]>.30878348 .
```

# 11　复算范围与剩余缺口

以下程序在支持 BigInt 的 JavaScript 环境独立运行。它会输出 12 个区间及约 .30878348774767 的权重下界、201 组三进边界样例和 359 个小行列式。前一项是有限区间证书，后两项用于检查推导中的下标和取整。无穷族的证明见第 6 至 7 节。

至此，联合分母仅靠网格已达到线性量级，原 F114 矩阵单独的例外方向仍未排除。对最小反例，端点本来就是整数。最直接的缺口仍是证明 A 的特殊同余与 0 < A < xₙ 无法同时成立。下一步应研究 P 和二进阶 a 的联合下界，尤其是 a = 0 且 P = 1 的情形。

```javascript
const S=10n**18n, H=2147483748n, M=715827915n
const max=(x,y)=>x>y?x:y, min=(x,y)=>x<y?x:y
const abs=x=>max(x,-x), mul=(x,y)=>x*y/S, div=(x,y)=>x*S/y
const ok=x=>{if(!x) throw Error("check failed")}
function root(n){
  let a=n, b=(a+1n)/2n
  while(b<a){a=b; b=(a+n/a)/2n}
  return a
}
// Check the common and distinct roots with exact integers.
{
const lam=[100000n,44300n,55700n,200000n],M0=715827915n
const A0=lam.map(x=>x*100n),A1=lam.map(x=>x*88n),K=10000000n
const r=[[7n,40n],[2n,1n]]
for(let x of [...A0,...A1])for(let k=1n;k<=24n;k++)
  if(40n*x>=7n*k*K && x<=2n*k*K)r.push([x,k*K])
r.sort(([a,b],[c,d])=>Number(a*d-b*c))
function tag(l,z,w){
  let [j,u,v,h]=l.map(x=>Number(x*w/(z*K)))
  if(h!=j+u+v+1) return null
  let f=[1n], T=1n
  for(let i=1;i<=h;i++) T*=BigInt(i)
  for(let a of [...Array(u).fill(1n),...Array(v).fill(9n)]){
    let g=Array(f.length+1).fill(0n)
    f.forEach((x,i)=>{g[i]+=a*x;g[i+1]-=x})
    f=g
  }
  const I=x=>f.reduce((a,b,i)=>{
    let k=BigInt(j+i+1); return a+b*(T/k)*x**k
  },0n)
  return [I(9n),I(1n)]
}
let mass=0n,count=0
for(let i=1;i<r.length;i++){
  const [a,b]=r[i-1],[c,d]=r[i],z=a*d+b*c,w=2n*b*d
  if(a*d===b*c) continue
  const x=tag(A0,z,w),y=tag(A1,z,w)
  if(!x||!y) continue
  const [A,B]=x,[C,D]=y
  if(!A||!C||A*D===B*C) continue
  for(let m of [A,C,A*D-B*C]){
    for(let p=2n;p<=192n;p++) while(m%p===0n)m/=p
    ok(abs(m)*40n<7n*M0)
  }
  let v=c*S/d+1n
  let loss=max(195n*(root(v*S/M0)+1n)/100n+1n,v/25000000n+1n)
  let width=c*S/d-a*S/b-2n-8n*S/M0-loss
  ok(width>0n)
  mass+=width; count++
}
ok(count===12 && mass>30878348n*S/100000000n)
console.log(count,Number(mass)/1e18)
}
// Exact checks at the 3-adic boundary for k = 20,...,86.
{
function vfact(a) {
  let v=0n
  while(a){a/=3n; v+=a}
  return v
}
let count=0
for(let k=20n;k<=86n;k++){
  let m0=(3n**k+1n)/2n,n=(3n*m0-13n)*15479n/15000n
  let t0=(15000n*n+15478n)/15479n+16n
  ok(t0===3n*m0+3n && 126n*3n**(k-4n)>n)
  for(let r=0n;r<3n;r++){
    let m=m0+r,b=443n*m/1000n,d=557n*m/1000n,N=m+b+d
    for(let i=0n;i<=1n;i++){
      let top=N+i
      for(let j=0n;2n*j<k-7n-r;j++){
        let w=vfact(top)-vfact(b-j)-vfact(top-b+j)
        ok(2n*j+w>=k-7n-r)
      }
    }
    let bound=2n*(m+d)-(182n*m+9999n)/10000n+(k-7n-r)-8n-n
    ok(bound>=k-4n)
    count++
  }
}
console.log(count,"grid checks")
}
// Small determinant identities, with every double layer retained.
{
function C(n,k){
  let y=1n
  for(let a=1n;a<=k;a++) y=y*(n+1n-a)/a
  return y
}
let count=0
for(let m=2n;m<=360n;m++){
  let b=443n*m/1000n,d=557n*m/1000n,N=m+b+d
  let F=[],Q=[]
  for(let i=0n;i<=1n;i++){
    let x=0n,y=0n
    for(let j=0n;j<=b;j++)x+=(-9n)**j*C(m-1n+i+j,j)*C(N+i,b-j)
    for(let j=0n;j<m+i;j++)y+=9n**j*C(m-1n+i+d-j,d)*C(b+j,b)
    F.push(x);Q.push(y)
  }
  ok(abs(F[0]*Q[1]-9n*F[1]*Q[0])===C(N,d)*C(m+b,b))
  let w=1n,z=1n
  for(let q=3n;q<=N;q*=3n){
    let a=N/q-m/q-b/q-d/q
    if(a===2n)w*=3n
    if(a>0n)z*=3n
  }
  ok(Q[0]%w===0n && Q[1]%w===0n)
  ok(F[0]%(3n*z)!==0n || 9n*F[1]%(3n*z)!==0n)
  count++
}
console.log(count,"determinants")
}
```
