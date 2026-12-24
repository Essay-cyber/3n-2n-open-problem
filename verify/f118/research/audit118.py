"""Independent finite arithmetic checks. No statistical extrapolation."""
from fractions import Fraction as F
from math import comb,factorial,gcd
from itertools import product
def test(b):
    if not b:raise ArithmeticError("audit failed")
def v(z,p):
    test(z!=0);k=0
    while z%p==0:z//=p;k+=1
    return k
def det(X,Y):return X[0]*Y[1]-X[1]*Y[0]
def raw(J,b,d,i):
    k=J-1+i
    K=factorial(J+b+d+i)//(factorial(k)*factorial(b)*factorial(d))
    def integral(x):
        return sum(F(K*comb(b,j)*comb(d,h)*(-1)**(j+h)*9**(d-h)*x**(k+j+h+1),k+j+h+1)
                   for j in range(b+1) for h in range(d+1))
    T=integral(9); P=integral(1)
    E=T/9**(J+d+i);Q=(P-T)/(-8)**(b+d+1)
    test(E.denominator==Q.denominator==1)
    return int(9**i*E),int(Q),int(T),int(P)
tags=pairs=0
for J,b,d in product(range(1,15),range(1,8),range(1,8)):
    A,B=raw(J,b,d,0),raw(J,b,d,1)
    N=J+b+d
    D=comb(N,J)*comb(N-J,b)
    test(abs(det(A,B))==D)
    for prime in [5,7,11,13,17,19,23,29]:
        if max(J,b,d)<prime<=N and N+1<2*prime:
            test(v(D,prime)==1)
            for E,Q,T,P in (A,B):
                test((T-9*P)%prime==0)
                test((8*T+9*(P-T))%prime==0)
                tags+=1
    test(D%gcd(A[1],B[1])==0)
    pairs+=1
print("integral pairs and tag tests",pairs,tags)
# Reverse the grid at a synthetic centre with a genuine 3-unit numerator.
# Test exact order and the residue of the scalar difference independently.
rows=fakes=0
for Y in range(1,150):
    if Y%3==0:continue
    for h in range(1,11):
        m=25;n=m+h;a=2**n*Y-3**n
        y=F(2**h*Y,3**h)
        test(y.denominator==3**h and y-F(3,2)**m==F(a,2**m*3**h))
        for k in range(12):
            test((y*3**k*35).denominator==1 if k>=h else (y*3**k*35).denominator!=1)
            rows+=1
        for D in (1,2,5,17,32,77,2**7*11*19):
            residue=0 if D==1 else a*pow(3**h,-1,D)%D
            v0=F(a,3**h)
            a1=residue+D*((v0-residue)//D+1)
            test(0<a1-v0<=D and (3**h*a1-a)%D==0 and 3**h*a1!=a)
            fakes+=1
print("predecessor grid and residue tests",rows,fakes)
# Compare adjoining powers and divisibility on samples not assuming failure.
cases=asym=0
for n in range(7,66):
    x=F(3,2)**n;Y=-(-x//1)
    for h in range(1,min(12,n)):
        for q in (1,5,9,15,27,81,385):
            for sign in (-1,1):
                m=n+sign*h
                y=F(round(q*F(3,2)**m),q);p,q0=y.numerator,y.denominator
                div=3**min(h,v(q0,3))
                if sign<0:
                    B=3**h*p-2**h*q0*Y
                    test(F(B,q0)==3**h*(y-F(3,2)**m)-2**h*(Y-x))
                else:
                    B=2**h*p-3**h*q0*Y
                    if div>1:
                        test(B%3!=0);asym+=1
                    div=2**min(h,v(Y,2))
                    test(F(B,q0)==2**h*(y-F(3,2)**m)-3**h*(Y-x))
                test(B%div==0)
                cases+=1
print("displacements and asymmetric cases",cases,asym)
# Exact dyadic window checks via modular distances at each visited leaf.
def window(start,power):
    steps=0;G=[52];sh=[]
    for i in range(power-4):
        h=16<<i;d=1+(117*h+199)//200
        G.append(G[-1]+d);sh.append((h,d))
    def walk(n,k,z):
        nonlocal steps
        if k==0:
            for j in range(16):
                m=n+j
                gap=((pow(3,m,2**(m+52))<<52)-(z<<m))%(1<<(m+52))
                test(gap<(2048<<m));steps+=1
                z=3*z//2
            return
        h,d=sh[k-1];W=1<<(h+G[k-1])
        walk(n,k-1,(z>>d)%W)
        walk(n+h,k-1,((z*3**h)>>(d+h))%W)
    walk(start,power-4,((3**start<<G[-1])>>start)%(1<<((1<<power)+G[-1])))
    return steps
print("dyadic comparisons",sum(window(u,k) for u,k in [(100,9),(991,10),(6440,11),(16383,10)]))
print("F118 AUDIT PASS")
