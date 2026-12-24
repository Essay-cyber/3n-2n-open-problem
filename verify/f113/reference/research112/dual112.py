"""Exact type-II windows for fixed V. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import gcd
from window112 import fixed_data,weight,two

def check(p):
    if not p:raise ArithmeticError('dual window verification failure')

def sign_runs(a,b,pred):
    """Partition [a,b] into constant runs of an increasing OR decreasing predicate."""
    if a>b:return []
    flag=pred(a)
    if pred(b)==flag:return [(a,b,flag)]
    lo,hi=a,b
    while hi-lo>1:
        m=(lo+hi)//2
        if pred(m)==flag:lo=m
        else:hi=m
    return [(a,lo,flag),(hi,b,not flag)]

def branches(l,r,signs):
    # For each monotone run of edges [i,j], the function is monotone on [i,j+1].
    if l==r:yield l,r
    else:
        for i,j,_ in signs:yield i,j+1

def poly_pieces(l,r,alpha,beta,gamma):
    """Cover [l,r] by ranges of constant sign of alpha*4**k+beta*2**k+gamma."""
    delta=sign_runs(l,r-1,lambda k:3*alpha*(1<<k)+beta>=0)
    for i,j in branches(l,r,delta):
        yield from sign_runs(i,j,lambda k:(alpha*(1<<k)+beta)*(1<<k)+gamma>=0)

def unite(ranges):
    out=[]
    for i,j in sorted(ranges):
        if out and out[-1][1]+1>=i:out[-1]=(out[-1][0],max(j,out[-1][1]))
        else:out.append((i,j))
    return out

def dual_windows(V,Y,X,L,first,last):
    """All k in [first,last] with rho_k * R_m^2 / ||Z_m(r_k)||^2 >= 1/32.
    V is the primitive base matrix. X, L are exact rational numbers."""
    X,L=F(X),F(L)
    if first<1 or first>last or L<=0 or not X<=Y<=X+L:raise ValueError('range')
    data=fixed_data(V,Y)
    h,g,a2,a3=data
    # X and L use the same denominator to keep all subsequent evaluations integral.
    den=X.denominator*L.denominator//gcd(X.denominator,L.denominator)
    A=[a*int(X*den)+b*den for a,b in V]
    B=[a*int(L*den) for a,b in V]
    dot=lambda a,b:sum(z*w for z,w in zip(a,b))
    aa,ab,bb=dot(A,A),dot(A,B),dot(B,B)
    C=den*den*sum((a*Y+b)**2 for a,b in V)
    changes=sorted({first,last+1}|{i for i in (a2+1,a3+1,two(g,2)) if first<i<=last})
    ans=[]
    for l,after in zip(changes,changes[1:]):
        r=after-1
        dn=3*(2 if l<=a2 else 1)*(3 if l<=a3 else 1)
        def score(k,right):
            t=1<<k
            val=aa+(t*(2*ab+t*bb) if right else 0)
            return 32*weight(data,k)*val>=C*9**k
        ans.extend((i,j) for i,j,f in sign_runs(l,r,lambda k:score(k,False)) if f)
        signs=poly_pieces(l,r-1,(8-dn)*bb,2*(4-dn)*ab,(2-dn)*aa)
        for i,j in branches(l,r,signs):
            ans.extend((u,v) for u,v,f in sign_runs(i,j,lambda k:score(k,True)) if f)
    return unite(ans)

def direct(V,Y,X,L,k):
    """Independent construction from the rescaled primitive matrix at each k."""
    p,q=2**k*Y,3**k
    W=[(q*a,2**k*b) for a,b in V]
    c=gcd(*W[0],*W[1])
    (a,b),(u,v)=[(i//c,j//c) for i,j in W]
    D=abs(a*v-b*u)
    h=gcd(a*p+b*q,u*p+v*q)
    Q=h*gcd(2,h,D//h)
    def norm(t):
        return (a*t+b)**2+(u*t+v)**2
    x=F(2,3)**k*X
    e=x+F(4,3)**k*L
    return 32*Q*max(norm(x),norm(e))>=9**k*norm(F(p,q))

if __name__=='__main__':
    from random import Random
    rng=Random(112)
    n=0
    for i in range(2100):
        Y=rng.choice([1,2,4,5,8,10,40,121,512])
        a2=rng.randrange(13);a3=rng.randrange(9)
        L=F(1,rng.choice([2,3,5,17,257,2**12,2**30]))
        X=Y-L*F(rng.randrange(11),10)
        while True:
            V=[(2**a2*rng.randint(-101,101),3**a3*rng.randint(-101,101)) for _ in range(2)]
            (a,b),(c,d)=V
            if a*d-b*c and gcd(a,b,c,d)==1:break
        lo=rng.randrange(1,6);hi=rng.randrange(6,49)
        windows=dual_windows(V,Y,X,L,lo,hi)
        check([k for l,r in windows for k in range(l,r+1)]==
              [k for k in range(lo,hi+1) if direct(V,Y,X,L,k)])
        n+=hi-lo+1
    print('type-II ranges',i+1,'individual steps',n)
    V=[[1,0],[0,1]]
    X=1-F(1,8192);L=F(1,4096)
    ex=dual_windows(V,1,X,L,1,40)
    check([k for l,r in ex for k in range(l,r+1)]==[k for k in range(1,41) if direct(V,1,X,L,k)])
    print('example',ex)
    print('F112 DUAL WINDOWS PASS')