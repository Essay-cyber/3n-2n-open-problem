"use strict";
// Integer-only scan, Node.js >=18. Intervals start at 100. No modular FFT assumption.
const check = (ok,reason) => { if(!ok) throw new Error(reason) };
const power = Number(process.argv[2] || '27');
check(Number.isInteger(power)&&power>=5&&power<=28,"power");
const length=2**power, g=52n, unit=1n<<g, mask=unit-1n;
const near=4096n, far=unit-near;
const guard=[g], K=[], sh=[], sm=[], cut=[];
let hits=0, visits=0, leaves=0;
const small=[], failures=[];
for(let n=2n;n<100n;n++) {
    const a=3n**n, b=2n**n, r=a%b, s=b-r, c=r<s?r:s;
    if(s*b<a) failures.push(Number(n));
    if(c*b<=a) small.push(Number(n));
    if(n!==2n && n!==4n) check(c*1000n**n>1162n**n,"small base");
}
check(!failures.length,"small floor");
console.log("direct n=2..99; nearest <= .75^n:",JSON.stringify(small),"floor failures:",JSON.stringify(failures));
check(3n**200n < 2n**317n,"growth");
check((unit*3n**100n*2n**15n + 3n**16n*4n**100n)<near*4n**100n*2n**15n,"sieve cutoff");
for(let i=1;i<=power-4;i++) {
    const s=16n<<BigInt(i-1);
    const delta=1n+(117n*s+199n)/200n;
    guard.push(guard[i-1]+delta);
    K[i]=(i===1?3n**16n:K[i-1]*K[i-1]);
    sh[i]=s+delta; sm[i]=delta; cut[i]=s+guard[i-1];
    check(2n*K[i] < (1n<<sh[i]),"ratio");
}
function walk(n,i,m) {
    if(i===0) {
        leaves++;
        for(let j=0;j<16;j++) {
            let r=m&mask;
            if(r<=near || r>=far) {
                hits++;
                const h=BigInt(n+j), b=1n<<h, a=3n**h, v=a%b;
                console.log("exact recheck",n+j);
                check(v*b>a && (b-v)*b>a, "check candidate");
            }
            m=m*3n>>1n;
        }
        visits+=16;
        return;
    }
    const bits=Number(cut[i]);
    walk(n,i-1,BigInt.asUintN(bits,m>>sm[i]));
    walk(n+2**(i+3),i-1,BigInt.asUintN(bits,(m*K[i])>>sh[i]));
}
const G=guard[power-4],a=3n**100n;
walk(100,power-4,BigInt.asUintN(Number(G)+length,G>=100n?a<<(G-100n):a>>(100n-G)));
check(visits===length && leaves===length/16,"length");
console.log("inclusive [100,"+(length+99)+"]","leaves",leaves,"visits",visits,"hits",hits,"PASS");
