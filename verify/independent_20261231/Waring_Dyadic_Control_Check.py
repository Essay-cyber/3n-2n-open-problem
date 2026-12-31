"""Exact checks for synthetic controls, not actual conjecture-index scans."""
from math import gcd
from fractions import Fraction
from random import Random

def floor_sum(n,m,a,b):
    """sum_{0<=i<n} floor((a*i+b)/m), nonnegative arguments."""
    ans=0
    while True:
        if a>=m:
            ans+=(n-1)*n*(a//m)//2
            a%=m
        if b>=m:
            ans+=n*(b//m)
            b%=m
        y=a*n+b
        if y<m:
            return ans
        n,b=y//m,y%m
        a,m=m,a

def hits(W,R,j,U,T):
    """Count u=1..U with |2^j u W|_R<=T."""
    if 2*T>=R:
        return U
    a=(pow(2,j,R)*W)%R
    base=floor_sum(U,R,a,a)
    low=U-(floor_sum(U,R,a,a+R-T-1)-base)
    high=floor_sum(U,R,a,a+T)-base
    return low+high

def threshold(n,p,j):
    if j<=p:
        t=Fraction(486*n,10000)
    elif 1000*j<=422*n:
        t=j-Fraction(329*n,1000)
    else:
        t=j-Fraction(382*n,1000)
    t=max(t,j-Fraction(195*n,1000))
    ceiling=-(-t.numerator//t.denominator)
    return 1<<(ceiling+1)

def control(n):
    Q=1<<n
    H=3**n
    X0=H//Q
    R=1
    p=0
    while 3*R<=X0:
        R*=3
        p+=1
    # Wide trial windows, far wider than the manuscript's U=2^(0.00025n).
    J=564*n//1000
    U=1<<(n//5)
    D=8*R*3**(n//100)
    rng=Random(n)
    residue=(-H)%8
    for attempt in range(100):
        E=rng.randrange((2*R)//3+1,R-8)
        E+=(residue-E)%8
        if E>=R or E%3==0:
            continue
        W=(E*pow(Q,-1,R))%R
        W+=R
        if W%2==0:
            W+=R
        if gcd(E,W)!=1:
            continue
        if any(hits(W,R,j,U,threshold(n,p,j)) for j in range(J+1)):
            continue
        for t in range(1,1001):
            F=E+t*D
            if gcd(F,W)==1:
                break
        else:
            continue
        if not F<1<<(605*n//1000):
            continue
        Hm,Hp=Q*W-E,Q*W-F
        assert R<W<3*R and 0<E<X0<F<Q//2
        assert E<W-1<F
        assert gcd(E,W)==gcd(F,W)==1
        assert E%8==F%8==(-H)%8
        assert Hm%R==Hp%R==0 and Hm%8==Hp%8==H%8
        assert (Hm-Hp)%D==0
        assert R*Q<Hm<3*R*Q and R*Q<Hp<3*R*Q
        # Certified implications: if integer residue > T_j,
        # and T_j >= 2 max(L_j,2^(j-.195n)), then both rational
        # perturbations satisfy the original lower bounds for all u<=U.
        assert F*U < (1<<(805*n//1000))
        return p,attempt+1,t,J+1,U.bit_length()-1
    raise RuntimeError(f"no illustrative pair found at n={n}")

if __name__=='__main__':
    rng=Random(173)
    for _ in range(1500):
        R=rng.randrange(3,100)
        W=rng.randrange(1,R)
        j=rng.randrange(15)
        U=rng.randrange(1,100)
        T=rng.randrange(0,R)
        brute=sum(min((pow(2,j,R)*u*W)%R,(-pow(2,j,R)*u*W)%R)<=T for u in range(1,U+1))
        assert hits(W,R,j,U,T)==brute
    print("1500 exact floor-sum checks passed")
    for n in [1024,1536,2048]:
        print(n,control(n))
