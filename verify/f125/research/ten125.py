"""Ten binomial lattices. Integer computations only; Python >= 3.10.
For a single sample run python ten125.py 3600.
The full H threshold is for proofs. Do not allocate this toy sieve at H.
"""
from math import comb,gcd,prod,isqrt
from fractions import Fraction as F
from sys import argv
def check(ok):
    if not ok:raise ArithmeticError("verification failed")
def primes(n):
    s=bytearray(b'\x01')*(n+1)
    for i in range(2,isqrt(n)+1):
        if s[i]:s[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if s[i]]
def params(n):
    N=(n+1)//2;D=(n+2)//3
    return N,D,1<<(3*D-n),3**(2*N-n),31*n//125,8287*n//20000
def powers(N,D):
    f=[]
    for p in primes(N):
        v=0;t=p
        while t<=N:
            v+=N//t-D//t-(N-D)//t;t*=p
        if v:f.append((p,p**v))
    return f
def bins(n):
    N,D,*_=params(n)
    a=[1]*10;spare=[]
    for p,q in powers(N,D):
        i=(10000*p-3370*n-1)//(318*n)
        if 0<=i<5:
            check(p>D and N>=p and q==p)
            a[i]*=p
        else:spare.append(q)
    for q in sorted(spare,reverse=True):
        k=min(range(5,10),key=a.__getitem__)
        a[k]*=q
    check(prod(a)==comb(N,D))
    return a
def data(n):
    """M, m_i, T=a*S_K, upper bound on bL+R. No ceiling or 3^n."""
    N,D,a,b,K,e=params(n)
    M=comb(N,D);w=M;z=w
    for i in range(1,K+2):
        w,h=divmod(w*(D-i+1),N-D+i)
        check(h==0)
        if i<=K:z=8*z+w
    check(3*D<=8*(N-D+1))
    # each tail term after the first is at most one third of its predecessor
    Bplus=b*F(3,4)**n+F(3*a*w,2*8**(K+1))
    return M,bins(n),F(a*z,8**K),Bplus
def norm(x):return x[0]*x[0]+x[1]*x[1]
def det(u,v):return u[0]*v[1]-u[1]*v[0]
def gauss(M,m,T,B):
    """Return (p, t), squared transformed norm and exact area.
    Raw vectors have t a multiple of m. All transformed rows divided by m."""
    h=M//m
    den=max(T.denominator,B.denominator)
    check(den%T.denominator==den%B.denominator==0)
    u=(h*den,0);v=(-int(T*den),int(B*den))
    X=norm(u);Y=norm(v);z=v[0]*u[0]
    while True:
        if X>Y:u,v,X,Y=v,u,Y,X
        if 2*abs(z)<=X:break
        q=(2*z+X)//(2*X)
        v=v[0]-q*u[0],v[1]-q*u[1]
        Y=Y+q*(q*X-2*z);z-=q*X
    check(X==norm(u) and Y==norm(v) and X<=Y and 2*abs(z)<=X)
    check(abs(det(u,v))==h*den*int(B*den))
    if u[1]<0 or (u[1]==0 and u[0]<0):u=-u[0],-u[1]
    k,r=divmod(u[1],int(B*den));check(r==0)
    p,r=divmod(u[0]+k*int(T*den),h*den);check(r==0 and gcd(p,k)==1)
    return (p,m*k),F(m*m*X,den*den),M*m*B
def cftest(M,m,T,B):
    """Find the unique candidate in a one-sided CF cylinder when 2*B*h<1."""
    h=M//m;check(2*B*h<1)
    a,d=T.numerator,T.denominator*h
    x,y=a,d
    P,Q,p,q=0,1,1,0
    while y:
        z,r=divmod(x,y)
        P,p=p,P+z*p;Q,q=q,Q+z*q
        if q>h:break
        x,y=y,r
    if q<=h:return None # exact last rational, distance zero
    err=P*d-a*Q
    if err>0 and h*err*B.denominator<B.numerator*d*Q:
        check((z+2)*h*B>1)
        return P,Q,z
    return None
def run(n):
    check(n>=120)
    M,blocks,T,Bp=data(n);B=F(1,1<<params(n)[-1])
    print('n',n,'M bits',M.bit_length(),'Bplus<=B',Bp<=B)
    print('group, modulus bits, area test, length exclusion, CF upper candidate')
    for i,m in enumerate(blocks):
        w,u,D=gauss(M,m,T,B)
        cap=(B*B+Bp*Bp)*M*M
        area=D>cap
        t=M//m
        cf='not tested'
        if 2*Bp*t<1:
            z=cftest(M,m,T,Bp)
            cf=('none' if not z else 'denominator divides' if t%z[1]==0 else 'wrong denominator')
        print(i+1,m.bit_length(),int(area),int(u>=cap),cf)
if __name__=='__main__':run(int(argv[1]) if len(argv)>1 else 3600)
