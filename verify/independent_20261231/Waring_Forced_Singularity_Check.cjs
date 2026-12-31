function verify() {
  const ok = x => {if (!x) throw Error("check failed")}
  const abs = x => x<0n ? -x : x
  const bits = x => abs(x).toString(2).length
  const dot = (a,b) => a.reduce((s,x,i)=>s+x*b[i],0n)
  const det = ([a,b,c]) => a[0]*(b[1]*c[2]-b[2]*c[1])
     +a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
  const round = (x,y) => (x<0n?-1n:1n)*((2n*abs(x)+y)/(2n*y))
  function reduce(R) {
    function sub(k,j,p,q) {
      const m=round(p,q)
      R[k]=R[k].map((e,i)=>e-m*R[j][i])
    }
    for(let k=1;k<3;) {
      const [x,y,z]=R, a=dot(x,x), b=dot(x,y)
      if(k===1) {
        sub(1,0,b,a)
        if(4n*dot(R[1],R[1])>=3n*a) k=2
        else {R[0]=R[1]; R[1]=x}
      } else {
        const c=a*dot(y,y)-b*b
        sub(2,1,a*dot(z,y)-b*dot(z,x),c)
        sub(2,0,dot(R[2],x),a)
        const w=R[2]
        if(4n*(a*dot(w,w)-dot(w,x)**2n)>=3n*c) break
        R[1]=w; R[2]=y; k=1
      }
    }
    return R
  }
  const n=10000n,b=n+1n,A=2n**n,B=3n**b
  const V=3n**n/A+1n,q=3n*V,U=A*q-B
  ok(V%2n===1n && U>0n && U<A && U>=q)
  const L=2n**1800n, r=L*U/A, s=L*U**2n/(A*A)
  const rows=reduce([[1n,r,s],[0n,L,0n],[0n,0n,L]])
  ok(abs(det(rows))===L*L)
  const stats=[], triples=[]
  for(const [h,y,z] of rows){
    ok((y-h*r)%L===0n)
    ok((z-h*s)%L===0n)
    const k=(h*r-y)/L, l=(h*s-z)/L
    const e1=abs(h*U-k*A), e2=abs(h*U*U-l*A*A)
    ok(abs(h)<2n**1300n && e1*2n**550n<A && e2*2n**550n<A*A)
    triples.push([h,k,l])
    stats.push([bits(h),bits(e1),bits(e2)])
  }
  ok(3n**100000n>2n**158496n && 3n**100000n<2n**158497n)
  for(const [l,d,k] of [[80n,25n,150n],[128n,40n,268n]]){
    const N=(l+1n)*(l+2n)/2n, m=N*l*l
    const margin=100000n*(N-1n-k)/d-158497n*l
    ok(margin>0n && 2n**(margin/10n)>4n*N)
    if(l===80n) ok(14n*m**4n < 8n*2n**99n)
    else ok(68n*m**4n*(N*l)**2n < 8n*2n**199n)
  }
  for(let i=1n;i<=300n;i++){
    const a=2n**(15n+i%12n),u=2n*i+1n,t=77n+i
    const r=1n+i%11n,p=i%r,d=1n+i%7n,v=d*r
    const C=i*i+7n,E=2n*i-1n,F=i**3n-23n
    const D=r*u-p*a, delta=d*D
    const J=a*C*C+D*(v*(r*t-p)*C+E*C-v*F)
    // Rebuild the rational first line of (4) from Y=-u0/v.
    const u0=-d*p
    ok(delta===a*u0+v*u)
    ok(J*v===a*C*C*v+delta*((v*t+u0)*r*r*C+E*r*C-r*F*v))
  }
  ok(abs(det(triples))===1n)
  return stats
}
console.log(verify())
