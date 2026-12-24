"""Integer-only simplex certificate for a uniform two-row bound."""
from functools import lru_cache
from math import isqrt
import sys
S=10**12
U=1<<25
def lg(x,y):
    # Rigorous downward log of 1 <= x/y <= 2, in units of S.
    t=S*(x-y)//(x+y)
    assert 0<=t<=S//3
    v=t;z=0
    for k in range(1,31,2):
        z+=2*v//k
        v=(v*t//S)*t//S
    return z
L2=lg(2,1)
@lru_cache(None)
def ln(x,y):
    # Lower error per lg < 200/S (see paper), correct negative exponents.
    k=x.bit_length()-y.bit_length()
    if k>=0:p,q=x,y<<k
    else:p,q=x<<(-k),y
    if p<q:k-=1;p*=2
    return lg(p,q)+k*(L2 if k>=0 else L2+200)
L3=ln(3,1)
def up(x,y):
    return -ln(y,x)
@lru_cache(None)
def ent(x):
    return x*ln(U,x) if x else 0
def dot(x,y):return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
def mid(x,y):
    assert all((a+b)%2==0 for a,b in zip(x,y))
    return tuple((a+b)//2 for a,b in zip(x,y))
def starts(v,k):
    x,y,z=v
    a,b,c=k*x//U,k*y//U,k*z//U
    if a+b+c==k:return None
    if a+b+c==k-2:
        if x*(b+1)>=y*(a+1) and x*(c+1)>=z*(a+1):a+=1
        elif y*(c+1)>=z*(b+1):b+=1
        else:c+=1
    assert a+b+c==k-1
    return a,b,c
def section(v,k,f):
    hi=U*S//k;lo=(U*S+k)//(k+1)
    for x,a in zip(v,f):
        if a>0:hi=min(hi,x*S//a)
        lo=max(lo,(x*S+a)//(a+1))
    return hi-lo
def box(tri,Z,eps,cap):
    eta=up(1500000,Z)
    cent=tuple(sum(v[i] for v in tri) for i in range(3))
    a,b,d=cent; r=a+b+d
    T=10*a+9*b+d; W=8*a+7*b-d
    L=100000
    x=max(1,min(L-1,(L*T-isqrt(L*L*(T*T-36*a*r)))//(2*r)))
    y=max(1,min(L-1,(L*W+isqrt(L*L*(W*W+32*b*r)))//(16*r)))
    p=ln(x,L),ln(L-x,8*L),ln(9*L-x,8*L)
    q=ln(L+8*y,L),ln(y,L),ln(L-y,L)
    # Dual weights w,t with 0<=w<=1; 0<=t<=log 2; t+w*eta<=log 3.
    opts=[(0,0),(0,L2),(S,0),(S,min(L2,L3-eta)),(min(S,(L3-L2)*S//eta),L2)]
    assert all(0<=w<=S and 0<=t<=L2 and t*S+w*eta<=L3*S for w,t in opts)
    rows=[]
    for v in tri:
        a,b,d=v
        E=sum(ent(x) for x in v)
        R=2*(a+d);T=3*(b+d)
        p1=dot(v,p);q1=dot(v,q)-eta*R
        rows.append([E//2+((S-w)*p1+w*q1)//S+t*(T-R) for w,t in opts])
    single=[0,0,0]
    for k in range(1,cap+1):
        f=starts(tri[0],k)
        if f is not None and all(starts(v,k)==f for v in tri[1:]):
            L=[section(v,k,f) for v in tri]
            if min(L)>=0:
                for i in range(3):single[i]+=L[i]
        if k>1 and k&(k-1)!=0 and k!=cap:continue
        margin=max(min(rows[i][h]+single[i]//2 for i in range(3)) for h in range(len(opts)))
        if margin>eps*U:return k,margin//U
    return 0,margin//U
def prove(Z,eps,cap,depth=24,replay=False):
    from pathlib import Path
    path=Path(__file__).with_name("tree129.txt")
    tree=[];data=iter(path.read_text().split()) if replay else None
    stack=[(((U,0,0),(0,U,0),(0,0,U)),0)]
    hist={};worst=S;count=0;dmax=0
    while stack:
        tri,d=stack.pop()
        if replay:
            bound=int(next(data))
            assert 0<=bound<=cap
            k,m=box(tri,Z,eps,bound) if bound else (0,0)
            assert k==bound
        else:
            k,m=box(tri,Z,eps,cap)
            tree.append(str(k))
        if k:
            hist[k]=hist.get(k,0)+1;count+=1;worst=min(worst,m);dmax=max(dmax,d)
        else:
            if d>=depth:
                print('unresolved',tri,m,'done',count,flush=True);return False
            a,b,c=tri;x=mid(a,b);y=mid(b,c);z=mid(c,a)
            for sub in [(a,x,z),(x,b,y),(z,y,c),(x,y,z)]:stack.append((sub,d+1))
    print('z x1e6',Z,'cap',cap,'triangles',count,'depth',dmax,'min x1e12',worst,flush=True)
    if replay: assert next(data,None)==None
    else: path.write_text(" ".join(tree)+"\n",encoding="ascii")
    print(sorted(hist.items()),flush=True)
    return True
if __name__=='__main__':
    if not prove(580775,500000,131072,replay='--replay' in sys.argv):raise SystemExit(1)
    print('barrier129 PASS')
