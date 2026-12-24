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
