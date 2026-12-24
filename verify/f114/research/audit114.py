"""F114 independent checks on artificial rational data; no sampling of unknown counterexamples."""
from fractions import Fraction as F
from math import gcd,prod
from random import Random
from collections import Counter
from audit113 import cf,ck,primes
from audit111 import mat,det
rng=Random(114)
cnt=Counter()

def fractions():
    # X = Y-delta is synthetic, with real pullback X_m = (2/3)^k X.
    for _ in range(240):
        Y=rng.choice([1,2,5,8,14,29,52,101,113])
        n=rng.randrange(15,67)
        a=rng.choice([5,7,11,13,17,19,23])
        delta=F(a,2**n)
        beta=rng.randrange(3000)
        factors=[p for p in [5,7,11,13,17,19,23,29,31,37] if (Y-beta)%p]
        base=factors[0]
        v0=pow(Y-beta,-1,base)
        U0=(1/delta-v0)/base
        A0=int(U0)
        ck(A0>1)
        for W in (base,prod(factors[:3]),prod(factors[::2]),prod(factors)):
            prev=None
            for k in range(9):
                q=3**k*W
                b=(2**k*beta*pow(3**k,-1,W))%W
                p=2**k*Y-3**k*b
                ck(gcd(p,q)==1)
                alpha=(F(2,3)**k*(Y-delta)-b)/W
                v=pow(p,-1,q)
                E=q*q*(F(p,q)-alpha)
                ck(E==6**k*W*delta)
                U=1/E-F(v,q)
                R=6**k*W//base
                j,r=divmod(2**k*v-v0,base)
                ck(0<=j<R and r==0 and U==(U0-j)/R and U.denominator>1)
                A=U//1
                ck(A==(A0-j)//R)
                low=6**k*W*A+2**k*v
                ck(low<=A0*base+v0 and (A0+1)*base+v0<=low+6**k*W)
                found=list(cf(alpha))
                pred=A0>=R+j
                ck((F(p,q) in found)==pred)
                if pred:
                    i=found.index(F(p,q))
                    ck(found[i-1].denominator==v and found[i+1].denominator==A*q+v)
                    ck(found[i]==max((x for x in found if x.denominator<=q),key=lambda x:x.denominator))
                    cnt['convergent']+=1
                else:cnt['excluded']+=1
                ck(prev is None or prev or not pred)
                prev=pred
                cnt['common divisor cells']+=1
def lattices():
    for _ in range(700):
        while True:
            a,c=(3*rng.randrange(-5,6) for _ in range(2))
            b,d=(2*rng.randrange(-7,8) for _ in range(2))
            V=[[a,b],[c,d]];D=abs(det(V))
            if D and gcd(a,b,c,d)==1:break
        for i in range(20):
            k=rng.randrange(0,7)
            h,l,r=(rng.randrange(-14,15) for _ in range(3))
            S=[[h,l],[l,r]]
            if i%4==0:S=[[D*u for u in row] for row in S]
            def A(V):return mat(mat(list(zip(*V)),S),V)
            W=[[3**k*x,2**k*y] for x,y in V]
            direct=all(z%(6**k*D)==0 for row in A(W) for z in row)
            B=A(V)
            via=(B[0][0]%(2**k*D)==B[0][1]%D==B[1][1]%(3**k*D)==0)
            ck(direct==via)
            cnt['lattice admitted' if direct else 'lattice rejected']+=1
    # Narrow artificial interval, T=1, G(5)=1 for k=1,2. F111 (2) bounds.
    V=[[3,-2],[0,20]];Y=1;D=abs(det(V));H=gcd(3*Y-2,20)
    ck(D==60 and H==1 and gcd(5,Y-14)==1)
    for k in (1,2):
        eta=gcd(6**k*H,D//H)
        rho=2*F(2,3)**k
        L=F(4,3)**k/10**6
        upper=rho+eta*L+(F(eta**2,4)+F(2*6**k*D,eta))*L**2/rho
        ck(3*rho//4==3*upper//4==2-k)
        ck(rho*F(3,2)**k//2==upper*F(3,2)**k//2==1)
        cnt['rounding example']+=1
def pack():
    # Small model: choose a reserve with high/low product ratio > max outside prime.
    B=[p for p in primes(12500) if p>10000]
    r=75
    low,high=B[:r],B[-r:]
    L,H=prod(low),prod(high)
    out=[p for p in primes(4000) if p>3400]
    ck(H>12500*L and all(4*y<=5*x for x,y in zip(low,high)))
    tree=prod(out)
    # Includes equality at the first and final allowed targets.
    for X in [L,H,tree*L]+[F(tree*L,6**k) for k in range(30)]:
        W=L;C=1
        for p in out:
            if W*p>X:break
            W*=p;C*=p
        for u,v in zip(low,high):
            Z=W//u*v
            if Z>X:break
            W=Z
        ck(W<=X and 5*W>4*X and W%C==0)
        cnt['packing']+=1
    # 30 steps with compatible roots and an exact continued fraction check.
    beta=0;Y=1;delta=F(1,2*tree*L)
    prefixes=[]
    for k in range(30):
        X=1/(2*6**k*delta);W=L;C=1
        for p in out:
            if W*p>X:break
            W*=p;C*=p
        for u,v in zip(low,high):
            Z=W//u*v
            if Z>X:break
            W=Z
        prefixes.append(C)
        ck(5*W>4*X and W<=X and W%C==0)
        for j in (k,k+1):
            t=F(2,3)**j/W
            alpha=t*(Y-delta)
            fr=list(cf(alpha))
            ck((t in fr)==(j==k))
            if j==k:
                pos=fr.index(t)
                ck(fr[pos+1].denominator//t.denominator in (1,2))
        cnt['paired exits']+=1
    ck(all(c%d==0 for c,d in zip(prefixes,prefixes[1:])))
if __name__=='__main__':
    fractions();lattices();pack()
    for a,b in sorted(cnt.items()):print(a,b)
    print("F114 AUDIT PASS")
