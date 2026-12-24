"use strict";
// Standalone integer certificate. No inputs. run44 takes a log function.
function run44(out) {
 const check=x=>{if(!x)throw new Error("F44 arithmetic assertion failed")};
 const X=2**29,F=2**20,R=64,L=2**16,G=2**20,scale=4;
 const A=841,C=1778,Y=C+2*A,K=4250,B=400000000000;
 const M0=Math.floor(12000000000/3)-1, Z=10n**14n;
 const goal=23415300000000n;
 const ceil=(x,y)=>(x+y-1n)/y;
 function root(x){
   let a=1n<<BigInt((x.toString(2).length+1)>>1);
   for(;;){const b=(a+x/a)>>1n;if(b>=a)return a;a=b}
 }
 function weight(i){
    const h=1n<<50n, t=h*BigInt(i-L)/BigInt(i+L);
    let sum=0n, v=t;
    for(let j=1n;j<=21n;j+=2n){sum+=v*2n/j;v=v*t/h*t/h;}
    return Number(sum*BigInt(G)/h);
 }
 const pre=new Uint32Array(X/R+1),fine=new Uint32Array(F+1);
 function sieve(){
    const w=new Int32Array(L);
    for(let i=0;i<L;i++)w[i]=weight(i+L);
    const l2=weight(2*L);
    const small=new Uint8Array(1<<14),seg=new Uint8Array(1<<19);
    for(let p=2;p*p<small.length;p++)if(!small[p])
       for(let i=p*p;i<small.length;i+=p)small[i]=1;
    let cnt=0,s=0;
    for(let u=0;u<X;u+=seg.length){
       seg.fill(0);
       for(let p=3;p<small.length;p+=2)if(!small[p]){
         let n=Math.max(p*p,Math.ceil(u/p)*p);
         if(n%2===0)n+=p;
         for(let i=n-u;i<seg.length;i+=2*p)seg[i]=1;
       }
       for(let i=0;i<seg.length;i+=2){
          const j=u+i;
          const value=Math.floor(s/262144);
          if(j%R===0)pre[j/R]=value;
          if(j<F){fine[j]=value;fine[j+1]=value;}
          if(j===2){s+=l2;cnt++;fine[3]=Math.floor(s/262144)}
          if(j===0||seg[i+1])continue;
          const p=j+1, e=31-Math.clz32(p);
          const a=e>=16?p>>>(e-16):p<<(16-e);
          s+=e*l2+w[a-L];cnt++;
       }
    }
    check(s<2**50 && Number.isSafeInteger(s));
    pre[X/R]=Math.floor(s/262144);fine[F]=pre[F/R];
    for(let i=0;i<=F/R;i++)check(fine[i*R]===pre[i]);
    out("sieve",X,cnt,s);
 }
 function band(lo,hi){
    const I=new Int32Array(K),D=new Int32Array(K),T=new Int32Array(K);
    let len=0,g=0n;
    const m=BigInt(lo);
    check(Y*hi<2**52 && X*C*K<2**52 && Y*lo>=1423*C*(K+1)+2*C);
    for(let k=2;k<=K;k++) {
       const i=Math.floor(2*A*k/Y), j=Math.floor(A*k/Y), d=Math.floor((C-A)*k/Y);
       if(i+j+d!==k-2)continue;
       const t=Math.min(i+1,2*j+2);
       if(Y*hi<X*C*k){
          I[len]=t;D[len]=d+1;T[len]=k;len++;continue;
       }
       let l=ceil(Z*BigInt(2*A),BigInt(C*t)),l2=ceil(Z*BigInt(C-A),BigInt(C*(1+d)));
       if(l2>l)l=l2;
       const eps=1n+root((195n*Z)**2n*BigInt(Y)/(10000n*BigInt(C*k)*m));
       const z=Z*BigInt(Y)/BigInt(C*k)-l-eps-ceil(2n*Z,m*BigInt(k))-ceil(Z,m*BigInt(d+1));
       if(z>0n)g+=z;
    }
    let groups=0,count=0,min=Z,arg=lo;
    function test(u,v){
       let s=0;
       const N=u+2*Math.floor(A*u/C),b=Math.floor(A*v/C),j=2*b,d=v-b;
       for(let i=0;i<len;i++){
          const x=Math.floor(Math.max(j/I[i],d/D[i]))+1,y=Math.floor(N/T[i])+1;
          if(x>=y)continue;
          const l=x<=F?fine[x]:pre[(x+63)>>>6],r=y<=F?fine[y]:pre[y>>>6];
          if(r>l+1)s+=r-l-1;
       }
       check(Number.isSafeInteger(s)&&s<=pre[X/R]);
       const slack=g+Z*BigInt(s)/BigInt(scale*v)-goal;
       if(slack<0n){
          if(u===v)throw new Error("not covered "+u+" "+slack);
          const t=Math.floor((u+v)/2);
          test(u,t);test(t+1,v);return;
       }
       if(slack<min){min=slack;arg=u}
       groups++;count+=v-u+1;
    }
    for(let u=lo;u<=hi;){
       const v=Math.min(hi,u+Math.floor(u/38000));test(u,v);u=v+1;
    }
    check(count===hi-lo+1);
    out("band",lo,hi,len,groups,String(min),arg);return groups;
 }
 sieve();
 let groups=0,bands=0;
 for(let lo=M0;lo<B;){
    const hi=Math.min(B-1,Math.floor(5*lo/4));
    groups+=band(lo,hi);bands++;lo=hi+1;
 }
 out("BRIDGE PASS",M0,B-1,bands,groups);
}

run44(console.log);
