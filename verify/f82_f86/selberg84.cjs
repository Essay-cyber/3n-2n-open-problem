"use strict";
// Standalone certificate for the Selberg family. ES2020, no imports.
function ok(b){if(!b)throw Error("certificate failed")}
const Q=10**10, loB=4729*10**6,hiB=4732*10**6;
const tiny=3999999999n,big=100000000000000000n;
// Log enclosure in units 10^-16 using the odd power series. 30 terms.
const H=10n**16n;
function near(a,b){
  ok(a>=b && a<=2n*b);
  let p=a-b,q=a+b,l=0n,u=0n;
  let num=2n*H*p,den=q;
  for(let i=1n;i<=59n;i+=2n){
    l+=num/(den*i);u+=num/(den*i)+1n;
    num*=p*p;den*=q*q;
  }
  ok(2n*num<den*61n);
  return [l,u+1n];
}
const L2=near(2n,1n),L3=near(3n,2n).map((x,i)=>x+L2[i]);
function lg(a,b){
  let k=0n;
  while(a<b){a*=2n;k--}
  while(a>2n*b){b*=2n;k++}
  return near(a,b)[0]+k*L2[k<0n?1:0];
}
const x=65663000n,y=70787000n,T=100000000n;
const l=[lg(x,T),lg(T-x-1n,T),lg(9n*T-x-1n,T),lg(y,T),lg(T-y-1n,T),
  lg(T+8n*y,T),lg(T+8n*y-x-1n,T),lg(1n,T)];
const ZZ={};
function real(b,c,h,i,z,M){
  const R=BigInt(Q),B=BigInt(b),C=BigInt(c);
  const Z=ZZ[z]??(ZZ[z]=lg(2n*BigInt(z),30000n));
  const v=R-2n*C, vh=2n*v-4n*BigInt(i);
  let r=2n*C*l[0]+C*l[1]+(R-C)*l[2]-3n*R*L2[1]+C*l[3]+(R-B)*l[4]+2n*B*l[5]
      +3n*R*Z+(v>vh?v:vh)*L3[0]+2n*BigInt(h)*l[6];
  let s=2n*l[7]-8n*L2[1]-l[5]+5n*Z;
  return Number((M*r+R*s)/(H*M)-1n);
}
// Quotient checked by exact multiplication. All Number integers < 2^53.
function fl(a,b){
  const q=Math.floor(a/b);
  if(q*b>a || (q+1)*b<=a)throw Error('floor');
  return q;
}
function error(y,M){
  const s=M===tiny?3*y:fl(y,10000000)+1;
  const a=Math.floor(Math.sqrt(s))+1;
  ok(a<500000 && a*a>=s);
  return Math.max(a,fl(y+49999999,50000000));
}
function arith(b,c,h,i,M,K){
  ok(K>=1&&K<=12000&&h>=0&&i<=11*Q/10&&i>=h&&M>=tiny);
  const e=M===tiny?3:1;
  const u=[2*b-e,b,Q-c],v=[2*c,c,Q-b],N=Q+2*b-e,W=Q+2*c;
  const cut=fl(Q,K);
  ok(BigInt(cut)**2n*M>5n*BigInt(Q)**2n);
  const pool=[],pos=new Set(),neg=new Set(),forms=[];
  function ix(x,s){
    x=s?x:Math.max(0,x-1);
    (s?pos:neg).add(x);
    if(!pool.includes(x))pool.push(x);
    return pool.indexOf(x);
  }
  function add(a,d){ forms.push([a.map(x=>ix(x,true)),d.map(x=>ix(x,false))]); }
  for(let j=0;j<3;j++){
    const k=(j+1)%3,m=(j+2)%3;
    const a=u[j]+u[k],d=v[j]+v[k];
    add([a,N+2*h],[...v,d+2*i]);
    add([a+h,a+2*h,h],[v[j],v[k],v[j]+i,v[k]+i,2*i]);
    add([N+h,N+2*h,h],[d,v[m],d+i,v[m]+i,2*i]);
  }
  // Lower contributions start at floor(x/j), upper ones at ceil(x/j).
  // Sort integers encoding a coordinate and an instruction in [0,17].
  let size=0;
  for(const [a,d] of forms)for(const t of a.concat(d))size+=fl(pool[t],cut)+1;
  ok(size<3000000);
  const buf=new Float64Array(size);
  let n=0;
  for(let k=0;k<9;k++){
    const [a,d]=forms[k];
    for(const t of a){
      const x=pool[t];
      for(let j=1;j*(cut+1)<=x;j++)buf[n++]=32*fl(x,j)+2*k;
    }
    for(const t of d){
      const x=pool[t];
      for(let j=1;j*cut<=x;j++)buf[n++]=32*(fl(x,j)+1)+2*k+1;
    }
  }
  ok(n<=size);
  const events=buf.subarray(0,n);events.sort();
  let prev=0,sum=0,loss=0,right=5*Q,j=n-1;
  const w=new Int32Array(9);
  while(j>=0){
    const y=Math.floor(events[j]/32);
    sum+=prev*(right-y);
    do{
      const d=events[j--]-32*y;
      w[d>>1]+=1-2*(d&1);
    }while(j>=0&&events[j]>=32*y);
    const level=Math.min(2,Math.max(0,w[0],w[1],w[2],w[3],w[4],w[5],w[6],w[7],w[8]));
    if(level!==prev)loss+=Math.abs(level-prev)*error(y,M);
    prev=level;right=y;
  }
  sum+=prev*(right-cut);
  loss+=prev*error(cut,M);
  ok(sum<=10*Q&&Number.isSafeInteger(loss));
  return sum-loss-(M===tiny?1120000:200);
}
function tail(M){
  const [s,t,u,r]=M===tiny?[141422n,377n,2715n,24n]:[707106782n,26592n,793701n,41n];
  ok(s*s>=5n*M && t*t>=s && u**3n>=5n*M && lg(1n,5n*M)>-r*H);
  ok((s+t+u*r)*BigInt(Q)<M*(M===tiny?560000n:100n));
  ok(real(loB,hiB,11*Q/10,11*Q/10,5805,M)>Q/4);
}
function prove(M,z,start,end,goal){
  let boxes=[[loB,hiB,start,end]],low=Infinity,count=0;
  while(boxes.length){
    let [b,c,h,i]=boxes.pop();
    const r=real(b,c,h,i,z,M),width=Math.max(2*(c-b),i-h);
    const K=M===tiny?(width>1e7?120:500):
        (width>1e7?100:width>1e6?700:width>290000?2300:6500);
    let v=r>goal?r:r+arith(b,c,h,i,M,K);
    if(v>goal){count++;low=Math.min(low,v);continue}
    ok(width>2000);
    if(2*(c-b)>=i-h){
      let j=fl(b+c,2);boxes.push([b,j,h,i],[j,c,h,i]);
    }else{
      let j=fl(h+i,2);boxes.push([b,c,h,j],[b,c,j,i]);
    }
  }
  console.log(String(M),z,start,end,count,low);
}
tail(tiny);tail(big);
prove(tiny,5830,0,4e7,300000);
prove(tiny,5805,4e7,11*Q/10,300000);
prove(big,5805,1e7,4e7,300000);
prove(big,5810,0,1e7,50000);
console.log('SELBERG PASS');
