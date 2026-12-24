"""Exact binary forms and a rank-three lattice test. No external packages."""
from math import gcd, prod, factorial, isqrt, comb
from fractions import Fraction as F
from height import check,flog
from functools import lru_cache
def primes(N):
    p=bytearray([1])*(N+1)
    for j in range(2,isqrt(N)+1):
        if p[j]:p[j*j::j]=bytes((N-j*j)//j+1)
    return [i for i in range(2,N+1) if p[i]]
def carry(J,b,d):
    N=J+b+d;G=C=1;ps=primes(N)
    for p in ps:
        k=p
        while k<=N:
            val=N//k-J//k-b//k-d//k
            if val==2:G*=p
            elif val==1:C*=p
            k*=p
    check(C*G**2==comb(N,J)*comb(N-J,b))
    return G,C,ps
def det(V):
    (a,b),(c,d)=V
    return a*d-b*c
def forms(n,J,b,d):
    M=b+d;m=M+1;N=J+M;A=J+d
    check(n>=3*m and n>=2*A)
    G,C,ps=carry(J,b,d);V=[]
    for i in (0,1):
        k=J-1+i
        # S_i(9), E_i(9) from binomial and beta expansions.
        S=(-1)**d*sum(comb(k+d-l,d)*comb(b+l,b)*9**l for l in range(k+1))
        E=sum((-9)**l*comb(k+l,l)*comb(N+i,b-l) for l in range(b+1))
        # K_i * binom(b,l)*(k+l)!d!/(k+l+d+1)! = binom(k+l,l)binom(N+i,b-l).
        check(E%G==S%G==0)
        V.append(((-1)**m*2**(n-3*m)*9**i*(E//G),3**(n-2*A)*(S//G)))
    check(abs(det(V))==2**(n-3*m)*3**(n-2*A)*C)
    g=gcd(*V[0],*V[1]);V=[tuple(x//g for x in row) for row in V]
    D=abs(det(V));rem=D;R=gcd(D,2)
    for p in ps:
        while rem%p==0:
            rem//=p
            if p%4==1:R*=p
    check(rem==1)
    return V,D,R,g,G
def plus(v,w,t=1):return tuple(x+t*y for x,y in zip(v,w))
def mul(v,w):
    a,b=v;c,d=w
    return (a*c,a*d+b*c,b*d)
def div(v,d):
    check(all(x%d==0 for x in v))
    return tuple(x//d for x in v)
def lattice(V,R):
    t=0
    while True:
        f=plus(V[0],V[1],t)
        if gcd(*f,R)==1:break
        t+=1
    a,b=f;c,d=V[1]
    r=gcd(a,R);q=R//r
    while gcd(r,q)>1:
        z=gcd(r,q);r*=z;q//=z
    k=(d*pow(b*q,-1,r)*q+c*pow(a*r,-1,q)*r)%R
    h=plus(V[1],f,-k)
    check(h[0]%R==h[1]%R==0)
    return [mul(f,f),div(tuple(2*x for x in mul(f,h)),R),div(mul(h,h),R)]
def endpoints(n,v):
    a,b,c=v
    check(b%2==0)
    x=6**n;y=x+3**n;u=4**n
    return tuple(a*w*z+(b//2)*(w+z)*u+c*u*u for w,z in [(x,x),(x,y),(y,y)])
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def nearest(a,b):
    check(b>0)
    return (2*a+b)//(2*b)
def shortest(B,n):
    # Standard LLL with delta=3/4, using the integer Gram minors in dimension 3.
    B=B.copy();W=[endpoints(n,v) for v in B]
    def sub(i,j,t):
        if t:
            W[i]=plus(W[i],W[j],-t)
            B[i]=plus(B[i],B[j],-t)
    while True:
        a=dot(W[0],W[0])
        sub(1,0,nearest(dot(W[0],W[1]),a))
        b=dot(W[0],W[1]);c=dot(W[1],W[1])
        if 4*c<3*a:
            B[0],B[1]=B[1],B[0];W[0],W[1]=W[1],W[0]
            continue
        p=dot(W[0],W[2]);q=dot(W[1],W[2])
        sub(2,1,nearest(a*q-b*p,a*c-b*b))
        sub(2,0,nearest(dot(W[0],W[2]),a))
        p=dot(W[0],W[2]);r=dot(W[2],W[2])
        if 4*(a*r-p*p)<3*(a*c-b*b):
            B[1],B[2]=B[2],B[1];W[1],W[2]=W[2],W[1]
            continue
        check(W[0]==endpoints(n,B[0]))
        return B[0],max(map(abs,W[0])), B
def norm(n,v):
    a,b,c=v;x=F(3,2)**n;y=x+F(3,4)**n
    u=[abs(a*t*t+b*t+c) for t in (x,y)]
    if a and x<F(-b,2*a)<y:u.append(abs(c-F(b*b,4*a)))
    return max(u)
def gram(V):
    return plus(mul(V[0],V[0]),mul(V[1],V[1]))
def test(n,j,b,do_reduce=True):
    M=n//3-1;J=int(j*M);B=int(b*M)
    V,D,R,g,G=forms(n,J,B,M-B);rho=D*F(3,4)**n
    H=gram(V);h=gcd(*H);check(R%h==0);u=norm(n,div(H,h))
    check(u>=rho/h)
    row=[n,J,B,flog(D),flog(R),flog(rho),flog(g),flog(h),flog(u)]
    if do_reduce:
        basis=lattice(V,R);v,w,basis2=shortest(basis,n)
        eta=F(w,16**n);k=rho**4/(36*R**3*eta**2)
        d=gcd(*v);pv=div(v,d);s=norm(n,pv)
        pos=int(4*pv[0]*pv[2]>pv[1]**2)
        import json
        with open("cert.jsonl","a",encoding="ascii") as fp:
            print(json.dumps([n,J,B,V,D,R,basis2]),file=fp)
        excluded=eta**2>12 or (k>1 and (not pos or s>=1))
        row.extend([flog(eta),flog(k),pos,flog(s),int(excluded)])
    print(*row,flush=True)
    return row
if __name__=='__main__':
    with open("cert.jsonl","w",encoding="ascii"):pass
    print("n J b D R rho g h Gram eta k pos primitive excluded (logs floored except n J b pos excluded)")
    for j,b in [('0.946','0.473'),('0.764','0.382'),('0.838','0.338')]:
        print('profile',j,b,flush=True)
        for n in [225,282,447,561,669,1200,1887,3003]:
            test(n,F(j),F(b))
    print("GRAM PASS")
