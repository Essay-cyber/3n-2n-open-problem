"""Reproduce Waring_Reference_Reconstruction_20261231.md.
Python 3.10+ and SymPy. Run without -O. The toy points are synthetic.
Exact arithmetic only. This is a small-parameter verification program.
"""
from fractions import Fraction as Q
from math import gcd, factorial
import sympy as sp

x, y, z, w = sp.symbols("x y z w")


def ln_bounds(n):
    t = Q(n-1,n+1)
    s = sum(2*t**(2*i+1)/(2*i+1) for i in range(40))
    return s, s+2*t**81/(81*(1-t*t))


def directions(H):
    first=[(0,1),(1,1),(-1,1)]
    if H>=2:
        first.append((1,2))
    yield from first
    for c in range(1,H+1):
        for a in range(-H,H+1):
            if gcd(a,c)==1 and (a,c) not in first:
                yield a,c


def constants():
    l3,h3 = ln_bounds(3)
    l2,h2 = ln_bounds(2)
    alpha = Q(".5849625007")
    assert alpha < l3/h2-1 < h3/l2-1 < Q(".5849625008")
    counts = {H:sum(1 for _ in directions(H)) for H in (255,320)}
    assert counts == {255:79279,320:124927}
    rows = [(7,".025",5159,20,255,35792,".3681"),
            (11,".025",5159,20,255,56200,".5783"),
            (14,".0135",0,20,255,71485,".4068"),
            (14,".0198",0,20,255,71485,".5832"),
            (21,".0135",0,60,320,107080,".5832"),
            (23,".0125",0,120,320,117232,".5839")]
    D = 2560
    for r,h,extra,start,H,need,bound in rows:
        b = start*10**6
        assert factorial(2*r)<2**200
        overhead = (H-1).bit_length()*D+r+extra+1+28
        assert 2*r*Q(h)+Q(200+2*r*overhead,b)<Q(bound)<alpha-Q(1,b)
        assert need == 2*r*D-r*r+1 <= counts[H]
    assert sum(D-j+1 for j in range(15))==38310
    assert 5106*14==71484
    b = 20*10**6
    assert 17*Q(".0135")+14*Q(".025")+Q(200+14*5159,b)<alpha
    assert 14*(Q(".0135")+Q(".0282"))+Q(200,b)<alpha
    assert 35*Q(".0135")==Q(".4725")<alpha
    assert 23*Q(".0135")+14*Q(".0125")==Q(".4855")<alpha
    print("All six parameter rows and height gaps OK",counts)


def composite_margins():
    # (1+d/sqrt(2**(14-d)))**1000 <= 2**bound; exact
    # arithmetic in Z[sqrt(M)] followed by one squaring.
    bounds=[16,45,93,170,289,460,695,1000,1374,1808,2290,2808,3350,3907]
    b=20_000_000
    a=Q(".5849625007")
    h=Q(".584964")
    K=Q(".0127")
    assert a-Q(1,b)>28*(Q(".0135")+Q(20509,b))+14*K
    assert Q(".5849625008")+Q(11,b)<h
    assert sp.primepi(16383)==1900
    assert 1+14*h*b<2**28
    margins=[]
    for d,c in enumerate(bounds,1):
        M=2**(14-d)
        u,v=1,0
        for _ in range(1000):
            u,v=M*(u+d*v),d*u+M*v
        t=2**c*M**1000-u
        assert t>=0 and t*t>=M*v*v
        assert 3**(2*d+2)*factorial(2*d-1)*d**d<2**300
        gap=K*d*(14+d)/28-Q(150+4+1900*28,b)-h*Q(c,14_000)
        assert gap>Q(".00346")
        margins.append(gap)
    assert 1+h*b<2**24 and Q(24,b)<Q(".00346")-Q(".0034")
    assert Q(".0034")-Q(".000875")-Q(1,b)>Q(".0025")
    print("All 14 composite-modulus bounds OK; minimum margin:",min(margins))


def root_examples():
    # Sample projective roots with both charts, repeated reductions
    # modulo small primes and CRT. All forms are primitive, separable.
    forms=[z, w, z*z-2*w*w, z*z+z*w+w*w, z**3-2*w**3,
           2*z*z+3*w*w, z**4+2*w**4, z**3-3*z*w*w+3*w**3]
    tests=0
    for P in forms:
        d=sp.Poly(P,z,w).total_degree()
        assert sp.Poly(P,z,w).is_irreducible
        disc=1 if d==1 else abs(int(sp.discriminant(P.subs(w,1),z)))
        terms=sp.Poly(P,z,w).terms()
        def zero(i,j,m):
            return sum(int(c)*pow(i,e,m)*pow(j,f,m) for (e,f),c in terms)%m==0
        for n in (2,4,8,16,27,81,125,343,625,72,150,225,324,720):
            count=1
            factors=sp.factorint(n)
            for p,k in factors.items():
                m=p**k
                roots=sum(zero(i,1,m) for i in range(m))
                roots+=sum(zero(1,j,m) for j in range(0,m,p))
                count*=roots
            assert count**2<=d**(2*len(factors))*disc
            tests+=1
    print(tests,"projective root tests including even and composite moduli: OK")


def bezout(a,b):
    p,q,r,s = 1,0,0,1
    while b:
        k=a//b
        a,b = b,a-k*b
        p,r = r,p-k*r
        q,s = s,q-k*s
    if a<0:
        return -a,-p,-q
    return a,p,q


def kernel(A,B,r,m):
    # Integral operations reduce the column of evaluations to (g,0,...).
    v = [pow(A,r-i,m)*pow(B,i,m)%m for i in range(r+1)]
    rows = [[int(i==j) for j in range(r+1)] for i in range(r+1)]
    vals = v.copy()
    for j in range(1,r+1):
        a,b = vals[0],vals[j]
        g,u,t = bezout(a,b)
        if not g:
            continue
        p,q = rows[0],rows[j]
        rows[0] = [u*a0+t*b0 for a0,b0 in zip(p,q)]
        rows[j] = [-(b//g)*a0+(a//g)*b0 for a0,b0 in zip(p,q)]
        vals[0],vals[j] = g,0
    assert gcd(vals[0],m)==1
    rows[0] = [m*t for t in rows[0]]
    assert abs(sp.Matrix(rows).det())==m
    assert all(sum(a*b for a,b in zip(row,v))%m==0 for row in rows)
    return rows


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def gram(B):
    U,L,M = [],[],[]
    for b in B:
        q=[Q(dot(b,u),ell) for u,ell in zip(U,L)]
        v=[Q(j) for j in b]
        for a,u in zip(q,U):
            v=[i-a*j for i,j in zip(v,u)]
        U.append(v)
        L.append(dot(v,v))
        M.append(q)
    return L,M


def reduce_exact(B):
    # Use the elementary adjacent exchange algorithm from section 3.
    B=[b[:] for b in B]
    n=len(B)
    i=1
    while i<n:
        for j in range(i-1,-1,-1):
            lens,mu=gram(B)
            z0=round(mu[i][j])
            if z0:
                B[i]=[a-z0*b for a,b in zip(B[i],B[j])]
        lens,mu=gram(B)
        if lens[i] >= (Q(3,4)-mu[i][i-1]**2)*lens[i-1]:
            i+=1
        else:
            B[i],B[i-1]=B[i-1],B[i]
            i=max(i-1,1)
    lens,mu=gram(B)
    assert all(abs(t)<=Q(1,2) for v in mu for t in v)
    assert all(2*t>=s for s,t in zip(lens,lens[1:]))
    return B,lens


def local(A,B,q,r,T0,a,c):
    m=c*q-a
    assert m>factorial(2*r)*(2**28*T0)**(2*r)
    assert gcd(a,c)==1 and gcd(A,B)==1 and c>0
    rows,lens=reduce_exact(kernel(A,B,r,m))
    assert abs(sp.Matrix(rows).det())==m
    k=max([i+1 for i,t in enumerate(lens) if t<=T0*T0]+[0])
    if k==0:
        return None
    common=sp.Poly(0,z,w,domain=sp.QQ)
    for row in rows[:k]:
        assert sum(map(abs,row))<=2**18*T0
        assert sum(v*B**j*A**(r-j) for j,v in enumerate(row))%m==0
        poly=sp.Poly(sum(v*z**j*w**(r-j) for j,v in enumerate(row)),z,w,domain=sp.QQ)
        common=sp.gcd(common,poly)
    assert 1<=common.total_degree()<=r
    return common.monic()


def canonical(expr,t1,t2):
    return sp.Poly(expr,t1,t2,domain=sp.QQ).monic().as_expr()


def reconstruct(A,B,q,D,r,H,L):
    # Each gcd gives left-nullspace linear constraints on the unknown slice.
    T0=2**r*H**D*L
    cols=[(i,j) for j in range(r+1) for i in range(D-j+1)]
    system=[]
    degree=0
    factors=[]
    for a,c in directions(H):
        delta=local(A,B,q,r,T0,a,c)
        if delta is None:
            return None, (a,c)
        e=delta.total_degree()
        factors.append((a,c,delta.as_expr()))
        dc=[delta.coeff_monomial(z**j*w**(e-j)) for j in range(e+1)]
        U=sp.Matrix(r+1,r-e+1,lambda j,k: dc[j-k] if 0<=j-k<=e else 0)
        vecs=U.T.nullspace()
        assert len(vecs)==e
        for vec in vecs:
            system.append([vec[j]*a**i*c**(D-i) for i,j in cols])
        degree+=e
        if degree>2*r*D-r*r:
            break
    if degree<=2*r*D-r*r:
        raise ValueError("Not enough directions for a conclusive interpolation")
    basis=sp.Matrix(system).nullspace()
    if not basis:
        return None, "empty linear system"
    vec=basis[-1]  # a nonconstant multiplier is allowed
    poly=sum(t*x**i*z**j for t,(i,j) in zip(vec,cols))
    by_z=sp.Poly(poly,z)
    cont=sp.gcd_list(by_z.all_coeffs())
    phi=sp.cancel(poly/cont)
    f=sp.Poly(sp.expand(phi.subs(z,x-y)),x,y,domain=sp.QQ)
    f=f.clear_denoms(convert=True)[1].primitive()[1]
    point=sp.Rational(A*q-B,A)
    if not (f.degree(y)==r and f.total_degree()<=D and f.is_irreducible
            and sum(map(abs,f.coeffs()))<=L and f.as_expr().subs({x:q,y:point})==0):
        return None,"candidate fails"
    return f.as_expr(),(factors,degree,len(basis))


def tests():
    # Choose a parametric curve with a degree-two slice at a generic
    # direction and a repeated root at X=0. Its reciprocal has a root
    # at infinity there. Thus both forms of degeneration are exercised.
    T=2**195
    q=T*T
    t=T**4+T**3
    H,L=8,2**10
    for A,B,Phi,root in [(1,t,(z-x**2)**2-x**3,z),
                          (t,1,(1-x**2*z)**2-x**3*z**2,w)]:
        expected=canonical(Phi.subs(z,x-y),x,y)
        D=sp.Poly(Phi,x,z).total_degree()+1
        f,report=reconstruct(A,B,q,D,2,H,L)
        assert f is not None and canonical(f,x,y)==expected
        facts,degree,dim=report
        assert dim==2
        assert any(a==0 and c==1 and g==root for a,c,g in facts)
        assert any(sp.Poly(g,z,w).total_degree()==2 for _,_,g in facts)
        assert any((c*q-a)%2==0 for a,c,_ in facts)
        assert any(c>1 for a,c,_ in facts)
        assert any(sp.Poly(g,z,w).total_degree()==2 and not sp.Poly(g,z,w).is_irreducible
                   for a,c,g in facts)
        print("Recovered",f,"| directions",len(facts),"sum",degree,
              "dimension",dim,"gcd at zero",root)
    # All congruence coordinates are too small to reach q with any
    # nonzero short vector, including those retained by (7).
    assert local(1,2**105,q,2,2**35,0,1) is None
    print("Single-direction rejection and even modulus: OK")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    constants()
    composite_margins()
    root_examples()
    tests()

