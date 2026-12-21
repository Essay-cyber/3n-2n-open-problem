// Plain JavaScript with BigInt. No external libraries.
function check(ok){ if(!ok) throw Error("invalid certificate") }
const sub=(a,b,t)=>a.map((x,i)=>x-b[i]*t);
const add=(a,b)=>a.map((x,i)=>x+b[i]);
const abs=x=>x<0n?-x:x;
const mul=([a,b],[c,d])=>[a*c,a*d+b*c,b*d];
function bin(n,k){
  if(k<0||k>n)return 0n;
  let a=1n;
  for(let j=1;j<=k;j++) a=a*BigInt(n+1-j)/BigInt(j);
  return a;
}
// Integral lift. Each row starts with constraints,
// then the value, optional derivative and Q coefficients.
function lift(M,B,s,j,y,d){
  let J=2*B-j, D=M-B+j, A=J+D, m=M+1;
  let S=3n**BigInt(3*m-2*A), R=(-1n)**BigInt(m);
  let N=J+s+2*j;
  let tar=Array(J-1).fill(0n).concat(y,d||[]), L=tar.length;
  tar.push(...Array(N).fill(0n));
  const mat=[];
  for(let i=0;i<N;i++){
    let z=k=>bin(m,k-i)*((k-i)%2?-1n:1n);
    const row=Array.from({length:J-1},(_,k)=>z(D+k+1));
    let e=0n,de=0n;
    for(let k=m+i;k>=A;k--){
      de=de*9n+e;
      e=e*9n-z(k);
    }
    row.push(R*e,S*9n**BigInt(i));
    if(d)row.push(R*de,S*BigInt(i)*9n**BigInt(i)/9n);
    row.push(...Array.from({length:N},(_,k)=>k===i?1n:0n));
    mat.push(row);
  }
  for(let i=0;i<L;i++){
    for(let k=i+1;k<N;k++){
      while(mat[k][i]){
        let v=sub(mat[i],mat[k],mat[i][i]/mat[k][i]);
        mat[i]=mat[k];mat[k]=v;
      }
    }
    let a=mat[i][i];
    check(a!==0n && tar[i]%a===0n);
    tar=sub(tar,mat[i],tar[i]/a);
  }
  check(tar.slice(0,L).every(x=>x===0n));
  return tar.slice(L).map(x=>-x);
}
// Normalize to u in [0,1], compare exact rational
// endpoint and vertex values. Units are one millionth.
function bound(n,[a,b,c]){
  let X=6n**n,H=4n**n,L=3n**n;
  let A=a*L*L,B=(2n*a*X+b*H)*L,C=a*X*X+b*X*H+c*H*H;
  let u=abs(C),v=abs(A+B+C);
  let num=u>v?u:v,den=H*H;
  if(A*B<0n && abs(B)<2n*abs(A)){
    let t=abs(4n*A*C-B*B);
    if(t>4n*abs(A)*num){num=t;den*=4n*abs(A)}
  }
  return (1000000n*num+den-1n)/den;
}
function verify(M,B,s,f,d,u,e,v){
  const t=(s-1)/2,n=BigInt(3*(M+1));
  const qs=[lift(M,B,s,0,f,d),lift(M,B,s,t,u,e),lift(M,B,s,t,v)];
  const a=mul(f,u),b=mul(f,v),c=add(mul(d,u),mul(f,e));
  const det=a.reduce((r,x,i)=>{
    let j=(i+1)%3,k=(i+2)%3;return r+x*(b[j]*c[k]-b[k]*c[j])
  },0n);
  const norms=[a,b,c].map(g=>bound(n,g));
  check(det!==0n && norms.every(z=>z<1000000n));
  console.log(String(n),norms.map(String),String(det));
  return qs;
}
const q39=verify(12,5,5,
  [-68339n,503764688988n],
  [-1139270421312704197n,8398194434595504126413136n],
  [41411n,-305263459161n],
  [-690357298423626303n,5089006712560405148954766n],
  [68339n,-503764688988n]);
const q63=verify(20,8,7,
  [-75557805n,9376238664436360860n],
  [44988370436199808693705755224n,-5582768032156073823437114924447708620872n],
  [24771664n,-3074004515870018730n],
  [14749459653480869353437644376n,-1830313279779785242303468818928033988118n],
  [-15111561n,1875247732887272172n]);
