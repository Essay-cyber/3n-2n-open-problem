# 华林取整问题中的有符号恒等式与三个移位的整除条件

2026 年 12 月 30 日　研究续稿，待独立审阅

**两个原始移位中的一次素因子可以进入同一个非零整数。** 这需要素因子还整除一个较小指标上的指定线性式。下文给出这个条件，证明每个指标都有可用的逼近方向，并量化仅靠三个移位时的限制。尚未证明可用方向中必有一个提供足够大的整除量，原猜想和全指标距离底数仍未突破。

# 1　问题和两个上界

设 n ≥ 512，令 h 为满足下式的整数。保留 E 的符号。

```math
Q=2^n,\quad H=3^n,\quad X=H/Q,\quad |h-X|<1,\quad 3\nmid h,\quad G=Qh,\quad E=G-H .
```

取 h 为 X 的上取整时，下面的取整等式失败等价于 0 < E < h，也等价于 0 < E < X。若最小反例的 h 被 3 整除，则前一指标取 2h/3 给出正误差 E/3 < X/3，同样失败。因此可要求最小反例满足上述本原条件。

```math
\left\lfloor\frac{H-1}{Q-1}\right\rfloor=\lfloor H/Q\rfloor .
```

令 r 为 n/3 的上取整。本文构造非零整数 D₁、D₂。在本原失败假设下，对第 2 节保证的每一对满足式（3）的整数都有

```math
\begin{aligned}
 0<|D_1|&<44(9/4)^r,\\
 0<|D_2|&<2^{23}(9\sqrt3/2)^r .
 \end{aligned}\tag{1}
```

两项上界的二进对数线性系数分别约为 0.389975 和 0.987469。特别地，n ≥ 2048 时后一上界小于 2ⁿ。上界本身不产生矛盾，必须另有足够大的整除量。

# 2　每个指标都存在可用的有理逼近

以下记号中的 d 是较小指标上的有符号余数，取正或负均可。

```math
\begin{gathered}
 \rho=3r-n\in\{0,1,2\},\quad J=(4/3)^{r/2},\quad B=3^{r/2},\\
 u=2^r z,\quad v=3^r j,\quad d=u-v .
 \end{gathered}
```

一般情形取互素正整数 z、j，满足

```math
1\le j\le J,\qquad |d|\le2^{-20}v. \tag{2}
```

每个 n 甚至有互素正整数满足更强的

```math
1\le j\le J,\qquad |d|< B. \tag{3}
```

证明如下。令 N 为 J 的整数部分，将 k(3/2)ʳ 的小数部分按顺序排在周长为 1 的圆上，其中 0 ≤ k ≤ N。最短相邻弧长至多为 1/(N+1) < 1/J。相减得分母 j ≤ N 和正整数 z，且 |j(3/2)ʳ − z| < 1/J。约分只会缩小或保持误差，乘以 2ʳ 即得式（3）。因 v ≥ 3ʳ，式（3）蕴含式（2）。

还需要一个共同的整数 Z。

```math
Z=2^{n-r}hj-3^{n-r}z,\qquad 6^rZ=Gv-Hu=Ev-Hd .\tag{4}
```

**既约分母的大小。** 将 u/v 约为 u₀/v₀。由 z、j 互素可知 gcd(u,v) 仅含 2、3 且整除 jz。又 z ≤ 2(3/2)ʳj ≤ 2B。因此 v₀ ≥ 3ʳ/z ≥ B/2 > 2¹³⁰，且 9 整除 v₀，后一点用到了 z 的三进赋值至多为 r/2 + log₃2。这也证明 d 非零。若 Z 为零，u₀/v₀ 等于 G/H，其既约分母恰为 H，但 v₀ ≤ v ≤ (2√3)ʳ < H，矛盾。

# 3　四次、五次齐次恒等式

用方括号记按 u 的升幂排列的系数。Uᵢ、Sᵢ、Kᵢ 为 i 次式，Fᵢ 为 i+1 次式。

```math
[c_0,\ldots,c_k]=\sum_{\nu=0}^k c_\nu u^\nu v^{k-\nu}.
```

```math
\begin{aligned}
 U_1&=2u-v,& S_1&=2v-u,\\
 K_1&=-u-v,& F_1&=-u^2+uv-v^2 .
 \end{aligned}
```

```math
\begin{aligned}
 U_2&=[352000,-581520,228153],\\
 S_2&=[715339,-1312299,595593],\\
 K_2&=[352000,474480,595593],\\
 F_2&=[352000,-229520,-716706,595593].
 \end{aligned}
```

逐项相乘即得两行恒等式。第一行控制实数误差，第二行决定哪些移位可以使用。

```math
\begin{aligned}
 u^3 S_i-v^3 U_i&=(u-v)^3 K_i,\\
 u^3 S_i-uv^2 U_i&=u(u-v) F_i .
 \end{aligned} \tag{5}
```

```math
F_2=(9u-8v)(81u-80v)(817u+550v).\tag{6}
```

## 第三个因子为何确定

置 v=1，以 y 代 u，记 P=y³S₂、U=U₂、F=F₂。要求 P−U 被 (y−1)³ 整除，且 P−yU=y(y−1)F。则

```math
U\equiv(1-y)F\bmod y^2,\qquad U\equiv-yF\bmod (y-1)^2 .
```

次数至多为 2 的 U 满足 U′(0)+U′(1)=2(U(1)−U(0))。代入上式得

```math
F(0)+F'(0)+F(1)-F'(1)=0. \tag{7}
```

对三次式 ay³+by²+cy+d₀，该条件就是 −2a−b+c+2d₀=0。指定两个根 c₁=8/9 和 c₂=80/81，以便接入第 5 节的原始移位。把 F=(y−c₁)(y−c₂)(ay+b₀) 代入式（7），下式分母非零，非零解必须有 a ≠ 0。第三个根被确定为

```math
\frac{2-c_1-c_2-c_1c_2}{1+c_1+c_2-2c_1c_2}=-\frac{550}{817}.
```

这是在上述次数和消失阶下的结论。式（5）验证了所列系数确实实现这一选择。

# 4　同一整数的三个表达式

定义

```math
D_i=3^\rho h j^3 U_i-2^\rho z^3 S_i .
```

利用 v³/H = 3^ρ · j³ 及 u³/Q = 2^ρ · z³，由式（4）、（5）得到

```math
\boxed{\begin{aligned}
 QD_i&=3^\rho E j^3 U_i-d^3 K_i,\\
 2^{n-r}D_i&=3^\rho j^2 Z U_i-zd F_i.
 \end{aligned}}\tag{8}
```

具体地，第一行把 G 写成 H+E。第二行在 Gv³Uᵢ/H−u³Sᵢ 中加减 uv²Uᵢ，再利用 Gv−Hu=6ʳZ 并除以 2ʳ。这两种写法没有对 E 或 d 取绝对值。

## 非零性

由式（2），代入 y=u/v，直接在 |y−1| ≤ 2⁻²⁰ 上估计各系数可得

```math
\begin{aligned}
 v/2<U_1<2v,\quad&-3v<K_1<0,\\
 -2048v^2<U_2<-1024v^2,\quad&2^{20}v^2<K_2<1500000v^2 .
 \end{aligned}\tag{9}
```

例如 U₂(1,1)=−1367，K₂(1,1)=1422073。把每个二次式在 1 处展开，代入上述半径，偏差均小于 2。

若 Dᵢ=0，将 u,v 的公因子消去，有

```math
G v_0^3 U_i(u_0,v_0)=H u_0^3 S_i(u_0,v_0).
```

以下把 Uᵢ、Sᵢ 简记为它们在既约整数对上的取值。由此 |Uᵢ| 整除 H u₀³ Sᵢ。逐项估计右端与 Uᵢ 的公因子。

- v₀ 被 9 整除，u₀ 为三进单位。U₁ 的首项系数 2 与 3 互素，U₂ 的首项系数 228153 恰含一个 3，故 gcd(Uᵢ,H) ≤ 3。

- 由于 u₀,v₀ 互素，有 gcd(Uᵢ,u₀³) ≤ |Uᵢ(0,1)|³ ≤ 352000³。

- Uᵢ、Sᵢ 的共同因子整除二者齐次结果式。其绝对值对 i=1,2 分别为 3 和 10877095327117671，均小于 2⁵⁴。可用 Sylvester 矩阵的伴随矩阵得到结果式分别乘 u₀ 和 v₀ 的 2i−1 次幂的整数线性组合，再用两者互素。二次式的具体计算见附录。

因此 |Uᵢ| < 3·352000³·2⁵⁴ < 2¹¹³。式（9）作用在 u₀,v₀ 上则给出 |Uᵢ| > 2¹²⁹，矛盾。故两个 Dᵢ 均非零。这个论证不要求 n 在模 3 下属于特定剩余类。

# 5　一次素因子的转移与去重

对非零整数 a，用 a⁎ 表示从 |a| 去掉全部 2 和 3 因子后的正整数。定义

```math
\begin{aligned}
 M_{i,h}&=\gcd(h^*,z^3 S_i),\\
 M_{i,E}&=\gcd(E^*,d^3 K_i),\\
 M_{i,Z}&=\gcd(Z^*,zd F_i),\\
 M_i&=\operatorname{lcm}(M_{i,h},M_{i,E},M_{i,Z}).
 \end{aligned}
```

由 Dᵢ 的定义和式（8），依次对 h⁎、E⁎、Z⁎ 取模。2 和 3 的幂在这些模数下都是单位，因此有精确等式

```math
M_i=\gcd\big(D_i,\operatorname{lcm}(h^*,E^*,Z^*)\big),\qquad 1\le M_i\le |D_i| .\tag{10}
```

同一素数从几条关系中出现时只能取最高赋值。特别地，Mᵢ 的定义允许不计算 Dᵢ 就先给出整除量。

## 两个已有移位与第三个移位

对 (a,b) 分别取 (8,9)、(80,81)、(−550,817)。令 Y=bu−av，N=bG−aH。由下式可精确转移全部与 6 互素的公因子。

```math
b\,6^r Z=vN-HY,\qquad \gcd(Y,N^*)=\gcd(Y,Z^*). \tag{11}
```

证明时逐素数考虑任意 ℓ > 3。若 ℓ 同时整除 Y、N，则 ℓ 不整除 b，否则由 N 和 (a,b)=1 得 ℓ 整除 H，矛盾。若 ℓ 同时整除 Y、Z，则 ℓ 不整除 v，否则式（4）迫使 ℓ 也整除 u，违反 gcd(u,v) 只含 2、3。由 Y 可知，在这两种情形下 b、v 都是 ℓ 进单位。故式（11）首式模 Y 给出两个公因子相同的 ℓ 进赋值。

记 T=gcd(Z⁎,F₂)。由式（6）、（8），T 整除 M₂。式（11）的三对线性式，在移除不影响结果的 3 的幂后为

```math
\begin{aligned}
 Y_1&=u-8\cdot3^{r-2}j,&N_1&=E+3^{n-2},\\
 Y_2&=u-80\cdot3^{r-4}j,&N_2&=E+3^{n-4},\\
 Y_3&=817u+550v,&N_3&=817E+1367H .
 \end{aligned}\tag{12}
```

令 Cₖ=gcd(Yₖ,Nₖ⁎)。由于 N₁−N₂=8·3ⁿ⁻⁴，有 gcd(C₁,C₂)=1。于是

```math
C_1C_2\mid\operatorname{lcm}(C_1,C_2,C_3)\mid T\mid M_2\mid D_2 .
```

只出现一次的素数也可以整除 D₂。它仍需命中同一方向上的 Yₖ。不能把 Nₖ 的所有大素因子都计入，也不能无条件把第三组和前两组直接相乘。

# 6　保留符号的判据与统一上界

设

```math
B_i=\max\big\{|d^3 K_i|,\ |3^\rho X j^3 U_i-d^3 K_i|\big\}.
```

若 0 < E < X，式（8）首行右侧作为 E 的一次函数，斜率非零。开区间内绝对值严格小于两个端点绝对值的最大值。结合式（10）得

```math
\boxed{\quad Q M_i\le Q|D_i|<B_i .\quad}\tag{13}
```

故任意一个满足式（2）的方向只要有 Q Mᵢ ≥ Bᵢ，便排除该 h 的本原失败。对 d < 0，由式（9）看出两个构造中的两项均相互抵消，Bᵢ 严格小于分别取绝对值再相加所得的界。对 d > 0 则同号相加。这个改动保留了常数上的收益，没有单独改进指数。

## 式（1）的证明

取满足式（3）的方向，有

```math
v\le(2\sqrt3)^r,\quad |d|^3<B^3,\quad
 3^\rho X j^3\le 2^\rho B^3\le4B^3 .
```

由式（9），B₁ < 11B³v，B₂ < (4·2048+1500000)B³v²。以 Q ≥ 8ʳ/4 除之，就得到式（1）。由 1.58496 < log₂3 < 1.58497 及 r ≤ (n+2)/3，n ≥ 2048 时有

```math
\log_2(2^{23}(9\sqrt3/2)^r)
 <23+\frac{(2.5\cdot1.58497-1)(n+2)}{3}<n .
```

因此，若对一个满足式（3）的方向证明 M₂ ≥ 2ⁿ，就足以排除 n ≥ 2048 的本原失败。这里的 M₂ 是奇数，所需的是大小下界，绝非要求它被 2ⁿ 整除。

# 7　只靠三个移位时的上限

对任意满足式（2）的方向，不假定本原失败，只用 |E| < Q，就有

```math
\boxed{\quad \frac{QT}{B_2}<2^{-12}\left(\frac{J}{j}\right)^4 .\quad}\tag{14}
```

特别地，j ≥ J/8 时，不能仅以 T 或其因子代替式（13）中的 M₂ 来排除反例。

证明如下。令 a=(3/2)ʳj，b=|d|。用两个端点之间的距离至少有一半被最大绝对值覆盖，再结合式（9），得到

```math
B_2\ge v^2\max(2^9 a^3,\ 2^{20} b^3)
 \ge v^2\,2^{38/3}a^2 b .
```

这里用到 3^ρ · X j³ = 2^ρ · a³。由式（4）得 T ≤ |Z| ≤ (Hb+Qv)/6ʳ。分别估计这两项。第一项用上述乘积下界和 n ≤ 3r，给出

```math
\frac{QHb}{6^r B_2}\le 2^{-38/3}\frac{4^r}{j^2a^2}
 =2^{-38/3}(J/j)^4 .
```

第二项只使用 B₂ ≥ 2⁹v²a³，给出

```math
\frac{Q^2v}{6^r B_2}
 \le 2^{-9}(256/243)^r j^{-4}
 = 2^{-9}(16/27)^r(J/j)^4 .
```

因 r ≥ 171，二者系数之和小于 2⁻¹²，式（14）得证。

**尚缺什么。** 式（3）始终有解，但没有保证可将 j 进一步缩小到 J/8 以下，更没有保证匹配公因子足够大。对于 j ≥ J/8 的方向，若希望用完整的 M₂ 达标，式（14）要求额外倍数满足

```math
\frac{M_2}{T}>2^{12}(j/J)^4 .
```

这个约束只针对当前判据。下一步可以把 M₂/T 中来自 h、E 以及 z、d 的贡献逐素数分开，检查哪些是已经计入 T 的素数，哪些能真正增大最小公倍数。仅增加同一 Z 的移位匹配数，仍受 |Z| 的上界约束。

# 附录　精确核验

下列 JavaScript 代码使用 BigInt。复制完整代码保存为 signed-transfer.js 后可用 Node.js 运行。代码检查四条多项式恒等式、两个结果式、第三个线性因子、整数表达式、端点上界和整除量。二次式的结果式使用二阶子式 Δᵢⱼ=UᵢSⱼ−SᵢUⱼ 计算，此处下标指系数位置，公式为 Δ₂₀²−Δ₂₁Δ₁₀。

在 12 个指定指标中取出 15 个本原相邻点，用连分数取得满足式（3）的方向，其中 3 个出现 T > 1。另用 8 个上取整点的已知一次素因子构造 z，使两个移位同时命中。这 8 个样例只需满足式（2）。共检查 46 个非零整数，包含 d 的两个符号。没有用这些样例估计成功概率，也没有在真实反例上测试过式（13）的前提。

```javascript
// Save as signed-transfer.js. Run with Node.js. All arithmetic on the data is BigInt.
function check(ok, reason) { if (!ok) throw Error(reason) }
const abs = x => x < 0n ? -x : x
function gcd(a,b) {
  a=abs(a); b=abs(b)
  while (b) [a,b]=[b,a%b]
  return a
}
const lcm = (a,b) => a/gcd(a,b)*b
function unit(x) {
  check(x!==0n,'zero')
  x=abs(x)
  for (const p of [2n,3n]) while (x%p===0n) x/=p
  return x
}
const rows=[
  [[-1,2],[2,-1],[-1,-1],[-1,1,-1]],
  [[352000,-581520,228153],[715339,-1312299,595593],
   [352000,474480,595593],[352000,-229520,-716706,595593]]
].map(row=>row.map(f=>f.map(BigInt)))
const roots=[[8n,9n],[80n,81n],[-550n,817n]]
function product(f,g) {
  const a=Array(f.length+g.length-1).fill(0n)
  f.forEach((x,i)=>g.forEach((y,j)=>a[i+j]+=x*y))
  return a
}
function equal(a,b) {
  check(a.length===b.length && a.every((x,i)=>x===b[i]),'coefficients')
}
function subtract(a,b) { return a.map((x,i)=>x-(b[i]||0n)) }
for (const [U,S,K,F] of rows) {
  const P=[0n,0n,0n,...S]
  equal(subtract(P,U),product([-1n,3n,-3n,1n],K))
  equal(subtract(P,[0n,...U]),product([0n,-1n,1n],F))
  const det=(i,j)=>U[i]*S[j]-S[i]*U[j]
  if (U.length===2) check(abs(det(1,0))===3n,'resultant 1')
  else check(abs(det(2,0)**2n-det(2,1)*det(1,0))===10877095327117671n,'resultant 2')
}
equal(roots.reduce((f,[a,b])=>product(f,[-a,b]),[1n]),rows[1][3])
check(2n**158496n < 3n**100000n && 3n**100000n < 2n**158497n,'log bounds')

function direction(r) {
  let a=3n**r,b=2n**r,p=0n,z=1n,q=1n,j=0n
  while (b) {
    const k=a/b
    if ((k*j+q)**2n*3n**r>4n**r) break
    ;[p,z,q,j,a,b]=[z,k*z+p,j,k*j+q,b,a%b]
  }
  check((2n**r*z-3n**r*j)**2n<3n**r,'approximation')
  return [z,j]
}
let count=0, matches=0, signs=new Set()
function verify(n,h,z,j,forced=1n) {
  const r=(n+2n)/3n,c=3n*r-n,Q=2n**n,H=3n**n,G=Q*h,E=G-H
  const u=2n**r*z,v=3n**r*j,d=u-v,Z=2n**(n-r)*h*j-3n**(n-r)*z
  check(G*v-H*u===6n**r*Z && 6n**r*Z===E*v-H*d,'Z')
  check(h%3n && abs(E)<Q && d && Z && abs(d)*2n**20n<=v,'range')
  check(gcd(z,j)===1n && j>0n && j*j*3n**r<=4n**r,'direction')
  const v0=v/gcd(u,v)
  check(v0>2n**130n && v0%9n===0n,'primitive denominator')
  const form=f=>f.reduce((s,x,i)=>s+x*u**BigInt(i)*v**BigInt(f.length-i-1),0n)
  const [h0,e0,w]=[h,E,Z].map(unit)
  if (forced===1n) signs.add(d>0n)
  for (const [i,row] of rows.entries()) {
    const [U,S,K,F]=row.map(form)
    const D=3n**c*h*j**3n*U-2n**c*z**3n*S
    check(D && Q*D===3n**c*E*j**3n*U-d**3n*K,'signed identity')
    check(2n**(n-r)*D===3n**c*j*j*Z*U-z*d*F,'transfer')
    const a=gcd(h0,z**3n*S), b=gcd(e0,d**3n*K), f=gcd(w,z*d*F)
    const M=lcm(lcm(a,b),f)
    check(a===gcd(D,h0) && b===gcd(D,e0) && f===gcd(D,w),'gcd')
    check(M===gcd(D,lcm(lcm(h0,e0),w)),'lcm')
    const A=3n**c*H*j**3n*U, L=Q*d**3n*K
    const QB=abs(L)>abs(A-L)?abs(L):abs(A-L)
    check(QB<=abs(A)+abs(L) && (d>0n || QB<abs(A)+abs(L)),'endpoints')
    if (E>0n && E*Q<H) check(Q*Q*M<QB,'failure implication')
    if (i===0) {
      check(U>0n && U<2n*v && K<0n && K> -3n*v,'linear')
      if (d*d<3n**r) check(QB*4n**r<Q*Q*44n*9n**r,'bound 1')
    } else {
      check(-2048n*v*v<U && U< -1024n*v*v && 2n**20n*v*v<K && K<1500000n*v*v,'quadratic')
      if (d*d<3n**r) check(QB**2n*4n**r<Q**4n*2n**46n*3n**(5n*r),'bound 2')
      const T=gcd(w,F)
      const m=roots.map(([a,b])=>{
        const Y=b*u-a*v, N=b*G-a*H
        const g=gcd(Y,unit(N))
        check(g===gcd(Y,w) && T%g===0n,'matched prime powers')
        return g
      })
      check(gcd(m[0],m[1])===1n && T%forced===0n && D%T===0n,'overlap')
      check(Q*Q*T*2n**12n*j**4n*9n**r<QB*16n**r,'matched ceiling')
      if (T>1n) matches++
    }
    count++
  }
}
for (const num of [512,513,514,515,521,600,767,1024,2048,2049,2050,4096]) {
  const n=BigInt(num), h=3n**n/2n**n
  for (const k of [h,h+1n]) if (k%3n) verify(n,k,...direction((n+2n)/3n))
}
check(signs.size===2,'sign coverage')
const ordinary=count/2, natural=matches
const samples=[[512,17,61],[513,67,89],[521,197,389],[767,13,131],
  [1024,457,107],[2048,257,641],[2049,277,17],[2050,61,23]]
for (const triple of samples) {
  const [n,p,q]=triple.map(BigInt), r=(n+2n)/3n
  const h=3n**n/2n**n+1n,E=h*2n**n-3n**n
  let z=3n**r/2n**r, step=1n
  for (const [l,k] of [[p,2n],[q,4n]]) {
    for (let a=2n;a*a<=l;a++) check(l%a,'prime')
    const A=E+3n**(n-k)
    check(A%l===0n && A%(l*l)!==0n,'multiplicity one')
    const target=(3n**k-1n)*3n**(r-k)
    let moves=0n
    while ((2n**r*z-target)%l!==0n) { z+=step; check(++moves<l,'CRT') }
    step*=l
  }
  verify(n,h,z,1n,p*q)
}
console.log({ordinary,natural,constructed:samples.length,count,matches})
```
