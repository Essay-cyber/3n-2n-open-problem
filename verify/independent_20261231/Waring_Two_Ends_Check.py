"""Integer/rational certificates for Waring_Two_Ends_20261230.md.
Python 3.9+. No third-party packages. No search over the conjecture.
"""
from fractions import Fraction as Q
from math import gcd
from random import Random

B0 = 20_000_000
D = 10**10
LO, HI = 5849625007, 5849625008
PTS = [(i, j) for i in range(129) for j in range(129-i)]
K_TABLE = [(8, 57, '0.2011'), (15, 197, '0.3762'),
           (22, 421, '0.5513'), (23, 460, '0.5763')]


def log_bounds(x, terms=40):
    t = Q(x-1, x+1)
    lo = sum(2*t**(2*k+1)/(2*k+1) for k in range(terms))
    return lo, lo + 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


def compare(u, v):
    """Sign of alpha*u+v, proved using the two rational endpoints."""
    if (u,v)==(0,0):
        return 0
    least, greatest = sorted((LO*u+D*v, HI*u+D*v))
    assert least > 0 or greatest < 0
    return 1 if least > 0 else -1


def gap_bounds():
    l2,h2 = log_bounds(2)
    l3,h3 = log_bounds(3)
    assert Q(LO,D) < l3/h2-1 < h3/l2-1 < Q(HI,D)
    # A leading monomial of nominal weight at most 23 has i<=39, j<=23.
    assert compare(40,-23)>0
    special = {(12,-7),(-29,17)}
    nominal, perturbed = {}, {}
    for u in range(-39,129):
        for v in range(-23,129):
            if compare(u,v)<=0:
                continue
            sign = compare(u-1,v)
            g = min(LO*u,HI*u) + D*v + min(30000*v,-9010000*v)
            nominal[u,v]=sign
            perturbed[u,v]=g
            if sign>=0:
                assert g >= LO
            elif (u,v) in special:
                assert g >= 195200000
            else:
                assert g >= 390000000
    assert all(nominal[d]<0 for d in special)
    print("gaps OK, special lower bounds",
          [Q(perturbed[d], D) for d in sorted(special)])


def shape_and_count():
    all_leads = {(i,j) for i,j in PTS if compare(i,j-23)<=0}
    assert len(all_leads)==484
    # Test the four finite sets, their sizes and the older weight cutoffs.
    for (k,size,bound),old in zip(K_TABLE,[84,168,252,269]):
        leads={(i,j) for i,j in PTS if compare(i+1,j-k)<0}
        assert len(leads)==size
        assert all(i+j>=k or (i,j) in leads for i,j in PTS)
        assert all(7*i+12*j>=old or (i,j) in leads for i,j in PTS)
        assert all(i<29 or j<7 for i,j in leads)
        # In each row j' there is at most one exponent i'. Check that
        # the nominal strip has exactly the claimed worst-case size.
        lengths=[sum(compare(i+1,j-z)>0 for z in range(k)) for i,j in leads]
        assert max(lengths)==k
        rate=Q('.026')+(k-1)*Q('.025012')
        assert Q(bound)-rate>Q('.00001')
        assert Q('.5849')-Q(bound) > Q('.0085')+Q(1,B0)
        print("k =", k, "leads =",len(leads),"max strip =",max(lengths),
              "exponent before overhead =",rate)
    old_leads={(i,j) for i,j in PTS if compare(i+1,j-23)<0}
    rows=all_leads-old_leads
    assert len(rows)==24 and {j for i,j in rows}==set(range(24))
    assert all(compare(i,j-23)<=0 and compare(i+1,j-23)>0 for i,j in rows)
    assert max(i+j for i,j in rows)==39
    basis={(i+r,j) for i,j in rows for r in range(89)}
    assert len(basis)==2136 and max(i+j for i,j in basis)==127
    print("boundary:",len(rows),"rows and",len(basis),"distinct monomials")


def margins():
    b=B0
    alpha=Q(LO,D)
    # Pruning and rounding errors, including shortened high prefix.
    assert Q('.000002')+Q(1,b) < Q('.000003')
    assert Q('.0009')+Q(2,b) < Q('.000901')
    assert alpha-Q('.019') > Q('.56596')
    assert Q('.56596')+Q('.01952') > Q(HI,D)
    assert 8385*3**128 < 2**216
    assert Q('.025')+Q(216,b) <= Q('.025011')
    assert Q('.025011')+Q(300,b)-alpha < -Q('.5599')
    assert Q('.025011')+Q(270,b)-Q('.039') < -Q('.013')
    assert -Q('.5599')+Q(1,b)<-Q('.013')
    width=Q(HI,D)+Q('.000901')-Q('.5599')
    assert width<Q('.02597')<Q('.026')
    assert Q('.025011')+Q(2,b)<Q('.025012')
    assert 460*b < 2**int(Q('.00001')*b)
    assert Q('.00001')*b/2 > 1   # b*2^(-.00001b) decreases
    assert Q('.02597')+Q(1,b)<Q('.026')
    # Total-size and relative accuracy in the repeated-strip construction.
    loss=89*Q(HI,D)+23*Q('.000901')+23*Q('.000003')+Q(160,b)
    gain=2135*Q('.0249')-loss
    assert gain>Q('1.07')
    assert Q('.0249')+Q(142,b)<Q('.025')
    assert Q(2136)*2**128 < 2**142
    print("integer width exponent <",Q('.02597'),
          "universal approximate relation exponent >",gain)


def arithmetic_margins():
    b=B0
    assert (Q(LO,D)-Q('.5849'))*b > 5
    assert (Q('.019')-Q('.0119')*(1+Q(HI,D)))*b > 1+Q(1)+Q(HI,D)
    assert Q(1,2)**10 < Q(1,100)
    assert Q(7)*Q(99,100)-Q(1,100)>6
    assert Q('.02499')+Q(142,b)<Q('.025')
    rows=[(i,j) for i,j in PTS if compare(i,j-23)<=0 and compare(i+1,j-23)>0]
    for degree,mu,lam in [(81,'0','0.59'),(128,'.67','.61'),(128,'0','1.28')]:
        R=degree-23
        L=degree-38
        assert 24*L*2**128 < 2**142
        for i,j in rows:
            for r in range(L):
                a=max(0,R-i-r)
                assert R<=i+r+a<=i+r+a+j<=degree
                assert i+r+j<=128
        e=(24*L-1)*Q('.02499')-L*Q(HI,D)-23*Q('.000904')-Q(mu)-Q(400,b)
        assert e>Q(lam)
        print("D, R, mu, lambda, lower exponent", degree,R,mu,lam,e)


def build_control(b,r):
    """The construction of Section 6 with all residues computed as integers."""
    s,m,ell=19*b//1000,5849*b//10000,119*b//10000
    A,B=1<<(b-1),3**b
    J=(B>>(b+s))<<s
    L=1<<m
    assert J>9*L and (1<<s)>3**(ell+1)
    u0=(-r)%L
    u0+=L*(((3-u0)*pow(L,-1,9))%9)
    u=J+(u0-J)%(9*L)
    assert J<=u<2*J and u%9==3
    N=3**(ell+1)
    q0=2*J+1
    a=((u+N//3-A*q0)*pow(2*A,-1,N))%N
    q=q0+2*a
    Bt=A*q-u
    assert Bt>>(b+s)==B>>(b+s) and Bt%L==r
    assert Bt%N==N//3 and B%N==0
    assert q%3==0 and gcd(q//3,6)==1
    V,e,C=q//3,u//3,Bt//3
    assert 0<e<V<A and A*V-C==e
    assert (C-1)//(A-1)!=C//A
    assert 2*((Bt+2*A-1)//(2*A))==q+1
    assert Bt<2*u*(2*A) and u*(2*A)<2*Bt
    return Bt


def control_tests():
    for b in (100000,120013):
        L=1<<(5849*b//10000)
        for r in [0,1,L-1,pow(3,b,L)]:
            build_control(b,r)
    print("8 exact two-end controls OK")


def normalized_value_tests():
    rng=Random(105)
    # B=Aq-U and integer q, without assuming A and B to be coprime.
    for _ in range(80):
        degree=rng.choice([81,128])
        R=degree-23
        A=2**rng.randrange(4,10)
        q=rng.randrange(7,50)
        U=rng.randrange(1,A)
        B=A*q-U
        r=rng.randrange(degree-38)
        r0=rng.randrange(r+1)
        j=rng.randrange(24)
        i=next(i for i in range(40) if compare(i,j-23)<=0 and compare(i+1,j-23)>0)
        a=max(0,R-i-r)
        def N(k):
            return Q(B**degree,A**R)*Q(A,B)**(i+r-k)*Q(U,B)**j*Q(A*q,B)**(a+k)
        assert N(0).denominator==N(r0).denominator==1
        assert N(r0)==q**r0*N(0)
    print("80 integer divisibility identities OK")


def exact_relation_bounds():
    degree=2048
    b=B0
    rows={(i,j) for i,j in PTS if compare(i,j-23)<=0 and compare(i+1,j-23)>0}
    L=degree-38
    N=L*len(rows)
    R=degree-23
    assert (L,N,R)==(2010,48240,2025)
    assert N<2**16
    assert (degree+1)*(degree+2)//2 < 2**22
    assert all(i>=23-j for i,j in rows)
    for i,j in rows:
        for r in range(L):
            e=max(0,R-i-r)
            assert R<=i+r+e<=i+r+j+e<=degree
    assert N*Q('.02489')==Q('1200.6936')
    assert 2048+2025+18<=4300
    upper=2049*Q(HI,D)+23*Q('.000901')+Q('.02489')+Q(4300,b)
    assert upper<1199<N*Q('.02489')
    assert Q('.02489')+Q(2048+16,b)<Q('.025')
    assert Q('.025')+Q(532,b)<Q('.02503')
    assert Q('.025')+Q(532,50_000_000)<Q('.025011')
    assert 2048*(1+Q(HI,D))+22<3300
    assert 43*Q(LO,D)>23
    assert 23+23*Q('.000003')+Q(78,b)<Q('23.001')
    assert Q(3300,b)+Q('.025')-43*Q('.58496')+Q('23.001') < -2
    assert Q('.02503')+Q(302,b)-Q(LO,D)<-Q('.5599')
    assert Q('.02503')+Q(270,b)-Q('.039')<-Q('.013')
    assert Q('.02503')+Q(2,b)<Q('.025031')
    assert Q('.026')+22*Q('.025031')+Q('.00001')<Q('.5767')
    assert Q('.5849')-Q('.5767')>Q('.0081')+Q(1,b)
    print("2048 degree:",N,"basis terms; evaluation exponent <=",upper,
          "; coefficient-box exponent",N*Q('.02489'))


def toy_exact_collision():
    # Small analog of the collision and common-factor division.
    # The target degree here is 3 in W, not 23. No large-b assertion is tested.
    from itertools import product
    from math import comb
    degree=8
    jmax=3
    R=degree-jmax
    rows=[(next(i for i in range(8) if compare(i,j-jmax)<=0 and
                compare(i+1,j-jmax)>0),j) for j in range(jmax+1)]
    terms=[(i+r,j,max(0,R-i-r)) for i,j in rows for r in range(4)]
    A,B,q=4,11,3
    X,Y,T=Q(A,B),Q(A*q-B,B),Q(A*q,B)
    values=[Q(B**degree,A**R)*X**i*Y**j*T**a for i,j,a in terms]
    assert all(v.denominator==1 for v in values)
    old={}
    for vec in product([0,1], repeat=len(terms)):
        z=sum(v.numerator*k for k,v in zip(vec,values))
        if z in old:
            diff=[x-y for x,y in zip(vec,old[z])]
            active=[(i,j,a,c) for (i,j,a),c in zip(terms,diff) if c]
            h=min(i for i,j,a,c in active)
            j0=min(j for i,j,a,c in active if i==h)
            assert h>=jmax-j0
            g={}
            for i,j,a,c in active:
                for k in range(a+1):
                    key=(i-h,j+jmax-j0+k)
                    g[key]=g.get(key,0)+c*comb(a,k)
            assert g.get((0,jmax),0)!=0 and all(g.get((0,j),0)==0 for j in range(jmax))
            assert max(i+j for i,j in g)<=degree
            assert sum(c*X**i*Y**j for (i,j),c in g.items())==0
            print("toy exact collision and coefficient extraction OK")
            return
        old[z]=vec
    raise AssertionError("no toy collision")


def unconditional_bounds():
    b=B0
    degree=2520
    R=degree-23
    count=0
    for j in range(24):
        for i in range(degree+1-j):
            a=max(0,R-i)
            assert R<=a+i<=a+i+j<=degree
            count+=1
    assert count==60228 and count*Q('.02487')==Q('1497.87036')
    bound=degree*Q(HI,D)+23+Q('.02487')+Q(3*degree+100,b)
    assert bound<Q('1497.14')<count*Q('.02487')
    assert Q('.02487')+Q(2543+16,b)<Q('.025')
    assert 2561*2562//2<2**22
    assert 2**22*43*5120**42<2**550
    assert 2560*(1+Q(HI,D))+22<4100
    assert Q(4100,b)+Q('.025')-43*Q('.58496')+Q('23.001')<-2
    assert Q(550,b)+Q('.025')<Q('.02503')
    assert Q(550,50_000_000)+Q('.025')==Q('.025011')
    print("unconditional:",count,"terms; evaluation exponent <=",bound,
          "; coefficient-box exponent",count*Q('.02487'))


def general_toy():
    # Same rectangular construction as Section 9 on two exact rational
    # pairs. One has s<t, so the integer values may have both signs.
    from itertools import product
    from math import comb
    degree,jmax,A,B=5,2,4,9
    R=degree-jmax
    idx=[(i,j,max(0,R-i)) for j in range(jmax+1) for i in range(degree+1-j)]
    for p,q in [(3,4),(4,3)]:
        X,Y,T=Q(A*(p-q),B),Q(A*q-B,B),Q(A*q,B)
        weights=[Q(B**degree,A**R)*X**i*Y**j*T**a for i,j,a in idx]
        assert all(w.denominator==1 for w in weights)
        seen={}
        for v in product(range(2),repeat=len(idx)):
            z=sum(w.numerator*k for w,k in zip(weights,v))
            if z not in seen:
                seen[z]=v
                continue
            active=[(i,j,a,u-w) for (i,j,a),u,w in zip(idx,v,seen[z]) if u!=w]
            h=min(i for i,j,a,c in active)
            j0=min(j for i,j,a,c in active if i==h)
            coeff={}
            for i,j,a,c in active:
                for k in range(a+1):
                    key=(i-h,j+jmax-j0+k)
                    coeff[key]=coeff.get(key,0)+c*comb(a,k)
            assert sum(c*X**i*Y**j for (i,j),c in coeff.items())==0
            assert coeff.get((0,jmax),0)!=0
            assert all(coeff.get((0,j),0)==0 for j in range(jmax))
            break
        else:
            raise AssertionError("general toy has no collision")
    print("signed rectangular collisions OK")


def identity_samples():
    # These small b only check identities, not asymptotic inequalities.
    rng=Random(71229)
    for _ in range(250):
        b=rng.randrange(64,260)
        A,B=2**(b-1),3**b
        s,m=19*b//1000,5849*b//10000
        J=(B>>(b+s))<<s
        X=Q(B,2**b)
        q=2*(B//(2*A))+1
        if A*q<=B:
            q+=2
        U=A*q-B
        assert U>0 and U%(2**m)==(-pow(3,b,2**m))%(2**m)
        t=Q(U,J)
        x0,y0=Q(1,2*J),t/2**b
        x,y=Q(A,B),Q(U,B)
        u,v=rng.randrange(-10,11),rng.randrange(-10,11)
        assert x**u*y**v==x0**u*y0**v*(J/X)**(u+v)
        assert y**7/x**12==Q(U**7*B**5,A**12)
        assert y**17/x**29==Q(U**17*B**12,A**29)
        # The added strip can use a surrogate U for any suffix.
        r=rng.randrange(2**m)
        candidate=J+(-r-J)%(2**m)
        assert J<=candidate<=2*J and (-candidate)%(2**m)==r
    print("250 identity tests OK")


if __name__=='__main__':
    gap_bounds()
    shape_and_count()
    margins()
    arithmetic_margins()
    control_tests()
    normalized_value_tests()
    exact_relation_bounds()
    toy_exact_collision()
    unconditional_bounds()
    general_toy()
    identity_samples()
