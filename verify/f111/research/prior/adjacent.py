from checkmin import *
from exact import cross,dot
from height import flog
def roundint(x):return (2*x.numerator+x.denominator)//(2*x.denominator)
def adjacent(n,J,b,B):
    M=n//3-1;d=M-b;V=affine(n,J,b);D=abs(V[0][0]*V[1][1]-V[0][1]*V[1][0])
    a=9*(M+J+1);c=10*J+9*b+d+10
    g=gcd(a,c);a//=g;c//=g
    H=[pull(V,D,D,f) for f in B]
    from gram import shortest
    E=shortest([(x,2*y,z) for x,y,z in H],0)[2]
    HH=[(i,j//2,k) for i,j,k in E]
    def coordinates(s):return [det(H[:i]+[s]+H[i+1:])//det(H) for i in range(3)]
    B=[coeff(B,coordinates(x)) for x in HH]
    H=HH
    check(all(pull(V,D,D,f)==t for t,f in zip(H,B)))
    A=abs(det(H))
    check(A==D)
    # Here w0=a*c*x+a*a*y, w1=a*c*z+c*c*y, w2=-y.
    def get(z):
        x,y,t=coeff(H,z)
        return [a*c*x+a*a*y,a*c*t+c*c*y,-y]
    # Aim for x=z=1, y=-min(a/c,c/a)/3
    center=(3*max(a,c),-min(a,c),3*max(a,c))
    co=[F(det(H[:i]+[center]+H[i+1:]),det(H)) for i in range(3)]
    best=None
    for i in range(0,n+8):
        z=[roundint(t*(1<<i)) for t in co]
        cand=get(z)
        if min(cand)<=0:continue
        p=coeff(B,z);u=F(uv(n,p),16**n)
        if best is None or u<best[0]:best=u,z,cand,p
        break
    check(best is not None)
    u,z,w,p=best
    # Search a small neighbourhood of the positive center in the original lattice coordinates.
    for v in product(range(-3,4),repeat=3):
        r=[x+y for x,y in zip(v,z)]
        if min(get(r))<=0:continue
        h=coeff(B,r);m=F(uv(n,h),16**n)
        if m<best[0]:best=m,r,get(r),h
    u,z,w,p=best
    rows=V+[[c*y-a*x for x,y in zip(*V)]]
    L=[sum(k*e for k,e in zip(w,T)) for T in zip(*[(x*x,2*x*y,y*y) for x,y in rows])]
    check(L==[a*c*D*x for x in p])
    # Show an integral normalization of the adjacent row using the same moment scale.
    check(4*p[0]*p[2]>p[1]**2)
    g=[[dot(x,y) for y in H] for x in H]
    g1=g[0][0];g2=g1*g[1][1]-g[0][1]**2
    mu=min(F(g1),F(g2,g1),F(det(g),g2))
    t=F(3,2)**n+F(3,4)**n
    eps=min((x*t+y)**2/k for (x,y),k in zip(rows,[1,1,a*a+c*c]))
    bound=eps**2*mu/D**2
    if b/M<.36:check(u<1)
    else:check(bound>1)
    raw=[sum(col) for col in zip(*[(x*x,2*x*y,y*y) for x,y in rows])]
    h=gcd(*raw)
    print(n,J,b,'equal_floor',flog(F(uv(n,raw),h*16**n)),'lower_floor',flog(bound)//2,'norm',flog(u),'bits(w)',max(w).bit_length(),'a,c',a,c,flush=True)
    return [n,J,b,a,c,w,p]
if __name__=='__main__':
    with open('adjacent.jsonl','w') as fp:
        for row in open('minima.jsonl'):
            n,J,b,key,B,*_=json.loads(row)
            if key!='full':continue
            record=adjacent(n,J,b,B)
            print(json.dumps(record),file=fp,flush=True)
    print('ADJACENT PASS')