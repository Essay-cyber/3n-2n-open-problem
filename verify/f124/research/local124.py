"""Two disjoint prime sets. Integer operations only; no powers 2^n or 3^n.
This diagnostic is an exclusion test, not a faster large-range sieve.
Run python local124.py 10000 for example. The uniform bound is for n>=H.
"""
from math import gcd,isqrt
import sys
PANELS=(
 ((391,611,(0,0,0)),),
 ((306,391,(0,0,0)),(223,277,(1,0,0)),(153,203,(1,0,1)),
  (123,138,(2,0,1)),(93,101,(2,1,2)),(77,87,(3,1,2)))
)
def require(t):
    if not t:raise ArithmeticError("inconsistent integer data")
def primes(N):
    a=bytearray(b'\x01')*(N+1)
    for i in range(2,isqrt(N)+1):
        if a[i]:a[i*i:N+1:i]=b'\0'*((N-i*i)//i+1)
    return [i for i in range(2,N+1) if a[i]]
def members(n,ps,i):
    for l,r,tag in PANELS[i]:
        for p in ps:
            if p*1000>r*n:break
            if p*1000>l*n:yield p,tag
def direction(n,p,tag):
    J,B,D=(t*n//18 for t in (5,2,4));N=J+B+D
    require(p>=5 and p*p>N+1)
    require((J//p,B//p,D//p)==tag and (N+1)//p==N//p==1+sum(tag))
    j,b,d=J%p,B%p,D%p
    require(j>0)
    h=p-j
    # normalized series c_0=1.  c_{-1}=0.
    x,y=0,1
    for k in range(h):
        x,y=y,(((10*k-9*b-d)*y+(b+d-k+1)*x)*pow(9*(k+1),-1,p))%p
    a,b=J*y%p,(N+1)*x%p
    require(a or b)
    return a,b
def norm(x):return x[0]**2+x[1]**2
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def canon(v):return v if v[0]>0 or (v[0]==0 and v[1]>0) else (-v[0],-v[1])
def primitive(v):
    k=gcd(*v)
    return canon((v[0]//k,v[1]//k))
def reduce2(a,b):
    while True:
        if norm(b)<norm(a):a,b=b,a
        q=dot(a,b);x=norm(a)
        if 2*abs(q)<=x:return canon(a),canon(b)
        m=(2*q+x)//(2*x)
        b=b[0]-m*a[0],b[1]-m*a[1]
def lattice(data):
    H=1;L=1;r=0
    for p,(x,y) in data:
        require(gcd(p,H*L)==1 and (x%p or y%p))
        if x%p==0:H*=p
        else:
            r+=L*((y-r*x)*pow(x*L,-1,p)%p)
            L*=p
    v,w=reduce2((H,(H*r)%L),(0,L))
    M=H*L
    require(abs(det(v,w))==M and 2*abs(dot(v,w))<=norm(v)<=norm(w))
    require(all(det(v,u)%p==det(w,u)%p==0 for p,u in data))
    return M,v,w
def assess(n):
    ps=primes(n*611//1000)
    vals=[]
    for i in range(2):
        data=[(p,direction(n,p,t)) for p,t in members(n,ps,i)]
        M,v,w=lattice(data)
        # Upper bound exp(.215144 n) via integer ceil(log_2(exp(.215144 n))).
        # .3104 ln(2)>.215144 is checked in proof124.py
        cap=1<<((3104*n+9999)//10000)
        vals.append((M,v,cap))
        print('panel',i+1,'primes',len(data),'M bits',M.bit_length(),
              'min squared bits',norm(v).bit_length(),'unique by area',norm(v)<M,
              'exceeds rounded cap',norm(v)>cap)
    print('parallel',det(vals[0][1],vals[1][1])==0)
    if n<2**31+100:print('diagnostic only: below analytic threshold')
    elif any(norm(v)>cap for M,v,cap in vals) or det(vals[0][1],vals[1][1])!=0:
        print('excluded')
    else: print('undecided')
if __name__=='__main__':
    assess(int(sys.argv[1]) if len(sys.argv)>1 else 10000)
