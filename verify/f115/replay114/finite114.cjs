"use strict";
// Integer lower weights for theta, exact on a grid of even endpoints below 2^24.
// Node 18+. Run after cert114.py produces bands114.json.
const fs=require("node:fs");
const check=x=>{if(!x)throw Error("finite certificate")};
const {bands,cut,goal,low}=JSON.parse(fs.readFileSync('bands114.json','utf-8'));
const L=2**16,G=2**20,top=2*cut,seglen=1<<19,F=2**24,R=64;
check(Number.isSafeInteger(top)&&top===600000000&&top%R===0&&low===44739275);
const P=new Uint32Array(top/R+1),S=new Uint32Array(F/2+1),scale=G/4;
function weight(i){
 const h=1n<<50n,t=BigInt(i-L)*h/BigInt(i+L);
 let s=0n,v=t;
 for(let j=1n;j<=21n;j+=2n){s+=2n*v/j;v=v*t/h*t/h}
 return Number(s*BigInt(G)/h)
}
let table=new Uint32Array(L);
for(let j=0;j<L;j++)table[j]=weight(L+j);
const l2=weight(2*L);
const small=new Uint8Array(25000),seg=new Uint8Array(seglen);
for(let p=2;p*p<small.length;p++)if(!small[p])for(let i=p*p;i<small.length;i+=p)small[i]=1;
let count=0,s=0;
for(let a=0;a<top;a+=seglen){
 seg.fill(0);
 for(let p=3;p<small.length;p+=2)if(!small[p]){
   let v=Math.max(p*p,Math.ceil(a/p)*p);
   if(!(v%2))v+=p;
   for(let i=v-a;i<seglen;i+=2*p)seg[i]=1;
 }
 for(let i=0;i<seglen&&a+i<top;i+=2){
    let x=a+i;
    if(x===2){s+=l2;count++}
    if(x%R===0)P[x/R]=Math.floor(s/scale);
    if(x<F)S[x/2]=Math.floor(s/scale);
    if(!x||seg[i+1])continue;
    let p=x+1,e=31-Math.clz32(p),idx=e<16?p<<(16-e):p>>>(e-16);
    s+=l2*e+table[idx-L]; count++;
 }
}
check(s<2**50&&Number.isSafeInteger(s));
P[top/R]=Math.floor(s/scale);S[F/2]=P[F/R];
for(let i=0;i<=F/R;i++)check(P[i]===S[i*(R/2)]);
console.log('sieve',top,count,s);
function above(x){return x<=F?S[Math.ceil(x/2)]:P[Math.ceil(x/R)]}
function below(x){return x<=F?S[Math.floor(x/2)]:P[Math.floor(x/R)]}
check(bands.length===190&&goal===1779700);
for(const [a,b,c,d] of bands)check(Math.max(a,c)*cut<2**50 && Math.max(b,d)<1e6);
let worst=1e12,start=0,bins=0;
for(let lo=low;lo<cut;){
 const hi=Math.min(cut-1,lo+Math.floor(lo/65536));
 let sum=0;
 for(const [a,b,c,d] of bands){
   // use exact floor of rational x, inward rounding of both endpoints
   const l=Math.floor(a*hi/b),u=Math.floor(c*lo/d)-4;
   if(u>l)sum+=Math.max(0,below(u)-above(l)-1);
 }
 // goal in 1e-6. All integer products < 2^53.
 check(sum>=0 && sum<2**33 && 4*goal*hi<2**53);
 const gap=sum*1000000-4*goal*hi;
 check(Number.isSafeInteger(gap));
 if(gap<worst){worst=gap;start=lo}
 bins++;lo=hi+1;
}
console.log('bands',bands.length,'bins',bins,'target',goal,'min integer margin',worst,'at',start);
check(worst>0);
console.log('F114 FINITE PASS');