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
