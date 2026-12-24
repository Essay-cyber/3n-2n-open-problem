"""Arithmetic heights for the five- and six-pole family, using exact integers and fractions."""
from fractions import Fraction as F
from math import gcd,lcm,comb,prod
from functools import lru_cache
from itertools import product
five=(99,352,441,121,144)
poles=(100,141,209,113,114,235)
primes=(2,3,5,7,11,13,19,47,113)
def check(x):
    if not x:raise ArithmeticError('check failed')
def v(x,p):
    check(x!=0)
    n=0
    while x%p==0:n+=1;x//=p
    return n
def mul(x,y):
    z=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):z[i+j]+=a*b
    return z
def add(x,y):
    z=[0]*max(len(x),len(y))
    for i,c in enumerate(x):z[i]+=c
    for i,c in enumerate(y):z[i]+=c
    return z
def den(c,a,b,d):
    A=8*(c-9)
    t=lcm((c-1)**2,A//gcd(9,A))
    return c**a*(c-1)*A**(d+1)*t**b
def hpoly(c,a,b,d):
    A=8*(c-9); W=[(c-1)**2,-2*(c+1),1]; B=[A,-9]
    P=mul(W,B);Q=add(mul([c+1,-1],B),mul([9*(d+1)],W))
    t=[F(1)]
    for k in range(b):
        num=sum((Q[j]-(k-j)*P[j+1])*t[k-j] for j in range(min(2,k)+1))
        t.append(num/((k+1)*P[0]))
    # numerator in y=1+c-X, retaining only y^b through y^(b+2)
    N=den(c,a,b,d)
    factor=F((-1)**d*N,c**a*(c-1)*A**(d+1))
    z=[0,0,0]
    E=add(mul([c+1,-1],[-A,9]),mul([-9*(d+1)],W))
    D=mul(W,B)
    for i in range(b+1):
        h=t[i]*factor
        check(h.denominator==1)
        for j in range(3):
            if 0<=b+j-i<=2:z[j]+=h.numerator*E[b+j-i]
            if 0<=b+j-i+1<=3:z[j]+=h.numerator*i*D[b+j-i+1]
    u=c+1
    poly=[z[0]+u*z[1]+u*u*z[2],-z[1]-2*u*z[2],z[2]]
    check(z[2]==-9*(b+d+2)*factor*t[b])
    return N,poly,t
def one(c,a,b,d):
    N=a+b+d+2; L=lcm(*range(1,N+1))
    B,[h0,h1,h2],_=hpoly(c,a,b,d)
    f=mul([comb(b,i)*(-1)**i for i in range(b+1)],
          [comb(d,i)*9**(d-i)*(-1)**i for i in range(d+1)])
    f=[0]*a+f+[0,0,0,0]
    w=[0]+[L//i for i in range(1,N+1)]
    y=[9**i for i in range(N+1)]
    s=[0]*(N+1)
    # symmetric coefficient table. For each diagonal j-i, accumulate (C-uv) quotient.
    out=[0]*3
    for j in range(N,-1,-1):
        acc=0
        for i in range(N-j,-1,-1):
            if i<a and acc==0:break
            k=i+j
            z=h0*f[i]*f[k]+h1*(f[i-1]*f[k]+f[i]*f[k-1])
            z+=h2*(f[i-2]*f[k]+2*f[i-1]*f[k-1]+f[i]*f[k-2])
            acc=c*acc-z
            if i:
                mult=2 if j else 1
                t=acc*w[i]*w[k]
                out[0]+=mult*t;out[1]+=t*((y[i]+y[k]) if j else y[i])
                out[2]+=mult*t*y[i+k] if i+k<=N else mult*t*y[i]*y[k]
        s[j]=-acc
    check(s[0]==0)
    for pos,(u,vv) in enumerate(((1,1),(1,9),(9,9))):
        M=0
        for X,Y in [(u,vv),(vv,u)]:
            t=0
            for i in range(1,N+1):
                t=c*t+((X*Y)**i)*w[i]
                M+=s[i]*w[i]*t*Y**(N-i)*(9//Y)**N
        out[pos]=F(out[pos]*y[N]+M,y[N]*L*L*B)
    return out
def flog(vv):
    check(vv>0)
    y=vv.numerator.bit_length()-vv.denominator.bit_length()
    if vv<F(2)**y:y-=1
    return y
def run(a,b,d,n,poles=poles):
    M=b+d; A=a+d+1; m=M+1
    N=a+b+d+2; L=lcm(*range(1,N+1))
    D=lcm(*(den(c,a,b,d) for c in poles)); E=L**2*D
    raw=[one(c,a,b,d) for c in poles]
    vec=[(-1)**d*(sum(t[:3])-sum(t[3:])) for t in zip(*raw)]
    check(all((t*E).denominator==1 for t in vec))
    P,Q,R=[int(t*E) for t in vec]
    check(P>0 and R>0 and P*R>Q**2)
    check((P-2*Q+R)%2**(6*m-3)==0 and (R-Q)%2**(3*m)==0)
    check(R%3**(4*A-2)==0 and Q%3**(2*A-1)==0)
    H=gcd(P,Q,R)
    x=F(3,2)**n;u=F(3,4)**n
    G=gcd(4**n*R,2*6**n*(Q-R),9**n*(P-2*Q+R))
    base=2**min(2*n,n+1+3*m,6*m-3)*3**min(4*A-2,n+2*A-1,2*n)
    check(G%base==0 and G%H==0 and (36**n)%(G//H)==0)
    q=G//H
    pol=[4**n*R//G,2*6**n*(Q-R)//G,9**n*(P-2*Q+R)//G]
    check(gcd(*pol)==1)
    Y=F(9**n*max(4**n*P,4**n*P+2**(n+1)*Q+R),4**n*G)
    check(Y==max(pol[0]*z*z+pol[1]*z+pol[2] for z in (x,x+u)))
    # J_0 is the exact raw common-denominator test threshold for K=G/base.
    J0=Y*(G//base)
    E0=lcm(*(t.denominator for t in vec))
    hc=H*E0//E
    check(hc*E==H*E0)
    check(R>2**(n+1)*abs(Q))
    print('row',len(poles),n,a,b,d,'log2floor D E E0 hc H',flog(D),flog(E),flog(E0),flog(hc),flog(H),
          'v2 v3',v(q,2),v(q,3),'raw P Q R',*(flog(abs(t)) for t in vec),
          'K threshold norm',flog(G//base),flog(J0),flog(Y))
    if n==282:
        for prime in primes:
            print('prime',prime,'vD',v(D,prime),'vE0',v(E0,prime),'vH',v(H,prime))
    return vec
if __name__=='__main__':
    for b,M in ((35,74),(44,93),(70,148),(88,186),(105,222)):
        for fam in (poles,five):
            run(2*b-1,b,M-b,3*(M+1),fam)
    print('HEIGHT PASS')
