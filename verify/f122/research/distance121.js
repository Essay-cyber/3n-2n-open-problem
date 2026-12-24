// F121 v37 • JavaScript ES2020, run with Node.js
const table = `
10033000 10080870 94120000 47060000 100680000
10080870 10285305 92920000 46460000 102280000
10285305 10563412 90803154 45468400 103210000
10563412 10723101 87201393 45236600 105660000
10723101 10857297 85009873 45084500 107200000
10857297 11045920 82801119 44857400 108740000
11045920 11110805 80684156 44839200 110420000
11110805 11112020 80521038 44848100 110560000
11112020 11112443 79260300 45291600 111120000
11112443 11113385 79254700 45288400 111130000
11113385 11114699 79245600 45283200 111140000
11114699 11116551 79234400 45276800 111160000
11116551 11119172 79216200 45266400 111180000
11119172 11123439 79190300 45251600 111220000
11123439 11131094 79144100 45225200 111290000
11131094 11141128 79076200 45186400 111380000
11141128 11155282 78982400 45132800 111510000
11155282 11175268 78851500 45058000 111700000
11175268 11195337 78839257 44891000 111900000
11195337 11234021 78501813 44835800 112220000
11234021 11285488 77899717 44803000 112700000
11285488 11363432 77015607 44763800 113420000
11363432 11471265 75789762 44693800 114420000
11471265 11667215 73799069 44644600 116140000
11667215 11865122 71440008 44429000 118100000
11865122 12061119 69150931 44213400 120060000
12061119 12613651 65624113 43623300 122950000
12613651 14287812 57547000 42453000 130300000
14287812 15032000 40977800 40977800 147100000
0 11608000 64659974 41835000 122125000
0 12000000 65721006 42315000 121550000
0 12500000 67257332 42905000 120625000
0 13000000 68603174 43525000 119925000
0 13500000 71983303 43915000 117125000
0 14000000 75448881 44330000 114400000
0 14500000 78653750 44945000 111825000
0 15000000 84779856 45050000 107350000
0 15500000 90970000 45485000 102830000
0 16000000 93150000 46575000 101160000
0 16200000 94000000 47000000 100550000
0 16250000 94220000 47110000 100380000
0 16270000 94310000 47155000 100310000
0 16280000 94360000 47180000 100270000
0 16290000 94410000 47205000 100230000
`.trim().split("\n")
const S=10n**18n, H=2147483748n, M=715827915n
const max=(x,y)=>x>y?x:y, min=(x,y)=>x<y?x:y
const abs=x=>max(x,-x), mul=(x,y)=>x*y/S, div=(x,y)=>x*S/y
const ok=x=>{if(!x) throw Error("check failed")}
function root(n){
  let a=n, b=(a+1n)/2n
  while(b<a){a=b; b=(a+n/a)/2n}
  return a
}
function series(t){
  let z=t,v=0n
  for(let i=1n;i<=49n;i+=2n){
    v+=2n*z/i; z=mul(mul(z,t),t)
  }
  return v
}
const L2=series(S/3n)
function ln(x){
  ok(x>S/100n && x<=16n*S)
  let k=0n
  while(x<S){x*=2n; k--}
  while(x>2n*S){x/=2n; k++}
  return k*L2+series(div(x-S,x+S))
}
const L3=ln(3n*S), rate=ln(5n*S)-L3
function check(row){
  let [a,b,j,u,c]=row.split(" ").map(BigInt)
  a*=10n**11n; b*=10n**11n
  j*=10n**10n; u*=10n**10n; c*=10n**10n
  const v=S-u,R=S+j,W=c*H/(3n*S), l=[j,u,v]
  ok(l.every(x=>x>=4n*S/10n && x<=S && mul(x,c)<1037999n*S/1000000n))
  ok(mul(R,c)>1944001n*S/1000000n && mul(R,c)<2075999n*S/1000000n)
  let G=0n
  for(let k=2n;k<=800n;k++){
    const f=l.map(x=>k*x/R)
    if(f[0]+f[1]+f[2]!=k-2n) continue
    let lo=l.map((x,i)=>x/(1n+f[i])+1n).reduce(max)
    let hi=(R-3n*S/W-1n)/k
    if(hi<=lo) continue
    ok(lo*W>1423n*S)
    const loss=94n*(root(lo*S/W)+root(hi*S/W)+2n)/100n
    G+=max(0n,hi-lo-loss-hi/25000000n-4n)
  }
  const E=mul(R,ln(R))-l.map(x=>mul(x,ln(x))).reduce((x,y)=>x+y)
  let X=10n*j+8n*u+S,Y=8n*j+8n*u-S
  let x=18n*j*S/(X+root(X*X-36n*j*R))
  let y=(Y+root(Y*Y+32n*u*R))*S/(16n*R)
  let f=mul(j,ln(x))+mul(u,ln(S-x))+mul(v,ln(9n*S-x))
  let g=mul(j,ln(S+8n*y))+mul(u,ln(y))+mul(v,ln(S-y))
  let dx=div(j,x)-div(u,S-x)-div(v,9n*S-x)
  let dy=div(8n*j,S+8n*y)+div(u,y)-div(v,S-y)
  ok(max(abs(dx),abs(dy))<10n**6n)
  let e=mul(max(0n,S-2n*mul(j+v,c)/3n),L3)+105n*S/H
  let p=mul(E+f-G,c)/3n+e, q=mul(E+g-G,c)/3n+e
  const test=t=>min(mul(min(c,t),L2)-p,
    L3-ln(116n*S/100n)-mul(t-S,rate)-q-mul(max(c-t,0n),L2))
  let slack=a?min(test(a),test(b)):
    min(mul(c,L2)-p,L3-L2+b*M/(3n*M+5n)-q)
  ok(slack>10n**10n)
  return [a,b,slack]
}
let end=10033n*S/10000n, mn=S, size=0
for(let [a,b,slack] of table.map(check)){
  if(a){ok(a===end && b>a);end=b;size++}
  mn=min(mn,slack)
}
ok(end===15032n*S/10000n)
ok(mul(5032n*S/10000n,rate)+ln(116n*S/100n)>L3-L2+10n**10n)
const l=ln(116140030n*S/100000000n)
ok(mul(10033n*S/10000n,l)>ln(116n*S/100n)+mul(33n*S/10000n,rate)+10n**10n)
console.log(size,table.length-size,Number(mn)/1e18)
// F120 numerical inputs and the enlarged range. Append after the parameter test.
{
for(let n=5n;n<100n;n++){
  let x=2n**n,r=3n**n%x
  ok((10000000n**n)*min(r,x-r)>11614003n**n)
}
ok(2n**52n*58070015n**100n<2048n*100000000n**100n)
ok(L3-l>mul(1369097177n*S/1000000000n,L2)+8000000000n)
ok(3n*L2/H<1000000000n)
ok(1199899539n<1199899780n && 1199899538n+220n<1199899780n)
function ranges(j,u,c,d,low1,high1,low2,high2) {
  const lo=x=>x*c, hi=x=>x*d
  const N=j+1000000000n, D=1000000000n-u,K=3000000000000000n
  const unit=K/1000n,err=5n*K/H+1n
  ok(hi(j)<low1*unit && hi(u)<low2*unit && hi(D)<low2*unit)
  ok(hi(N)<2n*low1*unit && lo(N)>high1*unit+err)
  ok(hi(N)<3n*low2*unit && lo(N)>2n*high2*unit+err)
  ok(hi(j)<2n*low2*unit && lo(j)>high2*unit+err)
  ok(2n*hi(j+D)<K)
}
ranges(945947368n,472973684n,1000000n,1003341n,326n,648n,218n,315n)
ranges(945947368n,472973684n,1000000n,1018341n,331n,648n,221n,315n)
ranges(682438777n,432334602n,1199900n,1199900n,337n,672n,228n,272n)
console.log("endpoints OK")
}
