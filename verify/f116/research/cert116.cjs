// F116. JavaScript ES2020, no packages. Save all parts in one file.
const out = [];
function check(ok) { if(!ok) throw Error("verification failed"); }
function abs(n){return n<0n?-n:n;}
function gcd(x,y){while(y){[x,y]=[y,x%y];}return abs(x);}
const M=44739275n;
// Exact band endpoints, with a common scale in the numerators.
function bands(z,K){
  const R=z.reduce((a,b)=>a+b);
  const cuts=[];
  for (const x of [...z,R]) for(let i=1;i<=K+1;i++)
    if(x*(K+1)>=R*i) cuts.push([x,i]);
  cuts.sort(([x,m],[y,n])=>x*n-y*m);
  const rows=[];
  for(let t=1;t<cuts.length;t++){
    const [x,m]=cuts[t-1], [y,n]=cuts[t];
    if(x*n===y*m)continue;
    const f=a=>Number(BigInt(2*a*m*n)/BigInt(x*n+y*m));
    const [j,u,v]=z.map(f);
    if(f(R)===j+u+v+1){check(j>=v&&f(R)<=K);rows.push([j,u,v]);}
  }
  check(rows.length===K);return rows;
}
function bits(a){
  a=abs(a);check(a!==0n);
  for(let p=2n;p<=192n;p++)while(a%p===0n)a/=p;
  return a*96n>M ? BigInt(a.toString(2).length):0n;
}
function losses(z,K){
  const terms=[0n,0n,0n];
  for(const [j,u,v] of bands(z,K)){
    let f=[1n];
    for(let a=0;a<u+v;a++){
      const c=a<u?1n:9n;
      f.push(0n);
      for(let t=f.length-1;t>0;t--)f[t]=f[t]*c-f[t-1];
      f[0]*=c;
    }
    let L=1n,A=0n,B=0n;
    for(let t=1n;t<=BigInt(j+u+v+1);t++)L=L/gcd(L,t)*t;
    for(let t=0;t<f.length;t++){
      const e=BigInt(t+j+1),h=f[t]*(L/e);
      B+=h;A+=h*9n**e;
    }
    [A,B,A-B].forEach((a,i)=>terms[i]+=bits(a));
  }
  out.push([K,...terms].join(' '));
  return terms.reduce((a,b)=>a+b);
}
const cost0=losses([83789,33855,66212],165);
const cost1=losses([1000,443,557],190);
// All rates are in units of 10^(-9). Products use directed rounding.
const D=10n**9n;
const ceil=(a,b)=>(a+b-1n)/b;
// 40 terms of log((1+x)/(1-x)), 0<=x<=1/2, with tail.
function ln(a,b){
  const S=10n**24n;
  let s=0n;
  for(let k=1n;k<80n;k+=2n)s+=2n*S*a**k/(k*b**k);
  const err=40n+ceil(8n*S,243n*2n**81n);
  const l=s*D/S;check((s+err)*D<(l+1n)*S);return l;
}
const l2=ln(1n,3n),l3=ln(1n,2n),l6=l2+l3;
const l=6n*l2-3n*(l3+1n),u=l+9n;
const mul=(a,b)=>a*b/D, up=(a,b)=>ceil(a*b,D);
const min=(a,b)=>a<b?a:b;
const max=(a,b)=>a>b?a:b;
const sigma=ceil((3n*M+5n)*(ln(4195n,15805n)+1n),M);
check(sigma<1632000000n);
check(2n*M<2n**27n&&27n*(l2+1n)<420n*M);
const P0=1502457859n-9543846n-ceil(cost0*(l2+1n),M);
const P1=1779700000n-ceil(cost1*(l2+1n),M);
const P2=1776616914n-ceil(cost1*(l2+1n),300000000n);
const gain=min(P1-1776589997n,P2-1774831567n);
const S0=P0-330015000n,cut=1160800000n,S=1161980000n;
check(S0>S&&cut+gain>S&&min(S0-cut,gain)>1100000n);
out.push(['pools',P0,P1,P2,S0,gain].join(' '));
// D0=0.52 sqrt(M), sqrt(M)>6688.
const t=520000000n;
check(M>6688n**2n);
const drop=up(l3+1n,ceil(up(t+ceil(6n*D,6688n),t+ceil(12n*D,6688n)),3n)+ceil(t,6688n));
check(drop<99621000n);
out.push('small orders '+drop);
const d=91000n,small=99621000n,lp=420n;
const L=26n*(l2+1n)+ln(7n,47n)+1n;
check(40n*M<27n*2n**26n&&(12n*L+D)*L<d*M*D);
function cover(label,a,b,r,C,J,n0,n1){
  const c=a+b,err=ceil(10n*D,M);
  const gap=mul(mul(D+r,b)-up(D-r,a),l2)-up(2n*r,u)-err;
  const unique=mul(b,l3)-up(a,l2+1n)-up(2n*r,u-mul(b,l2))-err;
  const free=l-up(a,l6+2n)-up(c,l2+1n)-up(2n*r,u)
             +mul(mul(r,b),l2)-4n*d-small-err;
  const need=up(r,u-mul(b,l2))+err;
  const cap=l-up(c,l6+2n)-ceil(l2+1n,M)-C-lp-d;
  const start=l-up(b,l6+2n)-ceil(l2+1n+n1*(l6+2n),M)-C-lp-d-J;
  const first=min(S-small-2n*d,C+n0*(J-lp));
  check(gap>0n&&unique>0n&&free>C&&C>need&&cap>0n&&start>0n);
  check(S-small-4n*d>C&&J>2n*d&&a*M>n1*D&&first>1062170000n);
  check((n1-1n)*(J-lp)>2n*(l3+1n));
  check(l-up(c,l2+1n)-ceil(2n*D,M)>569000000n);
  out.push([label,gap,unique,free,need,cap,start,first].join(' '));
}
cover('A',1000000n,416400000n,200000000n,115071000n,1700000n,560n,1400n);
cover('B',25000000n,397500000n,180000000n,105932000n,44500000n,22n,51n);
const shift=ceil(205n*(l2+1n),100n)-l3/2n+ceil(6n*(l2+1n),M);
check(1062170000n-shift>190500000n&&S-shift>290300000n);
out.push(['rigidity',1062170000n-shift,S-shift].join(' '));
// Two-row integral representation, before removing any extra content.
const H0=1492000000n,H1=1901650000n,U0=1193063000n,U1=1776592000n;
const Z0=330015000n,Z1=914000000n;
check(P0>H0&&min(P1,P2)+mul(114000000n,l3)-ceil(9n*(l3+1n),M)>H1);
const w=ceil((3n*M+5n)*u,3n*M);
check(Z0+w+ceil(l2+1n,M)<U0&&913543732n+w+ceil(2n*(l2+1n),M)<U1);
function den(H,Z,V,s,r,h,b,floor){
  const tail=up(h,u)-mul(mul(D+h,b),l2);
  const penalty=tail<0n?tail*cut/u:ceil(tail*s,l);
  const ans=H-max(Z+up(r,s),V+penalty)-ceil(6n*D,M);
  out.push('denominator '+ans);check(ans>floor);
}
den(H0,Z0,U0,cut,200000000n,200000000n,0n,66700000n);
den(H0,Z0,U0,cut,180000000n,180000000n,0n,89900000n);
den(H0,Z0,U0,sigma,180000000n,180000000n,0n,5200000n);
den(H1,Z1,U1,sigma,200000000n,70000000n,0n,10700000n);
den(H1,Z1,U1,sigma,200000000n,200000000n,397500000n,336000000n);

// Small exact checks, independent of the large-n hypotheses.
let orders=0,kernels=0,blind=0;
for(let p=5n;p<500n;p+=2n){
  let prime=true;
  for(let a=2n;a*a<=p;a++)if(p%a===0n)prime=false;
  if(!prime)continue;
  let r=1n,s=3n;
  while(s!==1n){s=s*3n%p;r++;}
  const g=gcd(r,6n),x=3n**(r/g);
  const f=g===1n?x-1n:g===2n?x+1n:g===3n?x*x+x+1n:x*x-x+1n;
  check(f%p===0n);orders++;
  for(const [A,B] of [[9n,1n],[81n,1n],[81n,17n],[243n,1n]]){
    if(A%p===0n)continue;
    const n=17n, old=3n**n;
    let beta=0n;
    while((2n**n*A*beta+(B-A)*old)%p!==0n)beta++;
    check(beta<p);
    for(const h of [0n,1n,p,2n*p+1n]){
      const y=old+h;
      const hit=(2n**n*A*beta+(B-A)*y)%p===0n;
      check(hit===((B-A)%p===0n||h%p===0n));
      kernels++;
      if((B-A)%p===0n&&h%p!==0n)blind++;
    }
  }
}
check(blind>0);
out.push(['orders / kernel checks / blind',orders,kernels,blind].join(' '));
out.push('F116 PASS');
console.log(out.join('\n'));
