"""Exact certificates for Waring_Weighted_Gaps_20261230.md. Python >=3.9.
No floating point, no search for actual counterexamples.
"""
from fractions import Fraction as F
from math import comb, gcd
from random import Random


def log_interval(x, terms=40):
    # log x = 2 sum t^(2j+1)/(2j+1), t=(x-1)/(x+1).
    t = F(x-1, x+1)
    lo = 2*sum(t**(2*j+1)/(2*j+1) for j in range(terms))
    return lo, lo + 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


def arithmetic():
    l2, h2 = log_interval(2)
    l3, h3 = log_interval(3)
    assert F('1.58496250072') < l3/h2 < h3/l2 < F('1.5849625008')
    assert 8385 * 3**128 < 2**216
    old, b = 30000, 20_000_000
    assert F('.5849625008')+F(1,old) < F('.584996')
    assert F('.5849625008')+F(1,b)+F(1,1000*b) < F('.584962551')
    assert F('.025')+F(216,old) == F('.0322')
    assert F('.025')+F(216,b) < F('.025011')
    assert F('.01952')+F(216,b) == F('.0195308')
    assert (F('1.584962501')-F('1.5849625008'))*b > F(1,1000)
    assert (F('1.58496250072')-F('1.5849625007'))*b > F(1,10000)
    assert sum(7*i+12*j < 84 for i in range(129) for j in range(129-i)) == 51
    print("logarithms and coefficient bounds OK")


def small_values():
    for cut, amin, amax, cmin, cmax, dlo, dhi, h, eps, num, maxdiff in [
            (168,'.5849625','.584996','.9991','1.000002',
             '.019536','.026252','.0322','.0138',186,17),
            (252,'.5849625007','.584962551','.99999995','1',
             '.01955','.019552','.025011','.01107',405,29)]:
        amin, amax, cmin, cmax, dlo, dhi, h, eps = map(
            F,(amin,amax,cmin,cmax,dlo,dhi,h,eps))
        assert 12*amin-7*cmax >= dlo and 12*amax-7*cmin <= dhi
        ids = [(i,j) for i in range(129) for j in range(129-i) if 7*i+12*j < cut]
        assert len(ids)==num
        mx=max(i for i,j in ids)
        assert max(i for i in range(mx+1) if i % 12 == 5)==maxdiff
        gap = min((cmin-maxdiff*dhi)/12,(2*cmin-mx*dhi)/12)
        assert gap > h+eps
        assert mx//12 == cut//84-1
        print("weight <",cut,"terms",num,"tail exponent after height >=",gap-h)
    assert F('.0322')-F('.019536')+F(1,30000) < F('.0128')
    assert (F('.0138')-F('.0128'))*30000 > 1
    assert F('.025011')-F('.01955')+F(2,20_000_000) < F('.0056')


def gap_and_dimension():
    # Integers in units 10^-9. Lower weights bound actual monomial sizes.
    u = 10**9
    a0,a1,c0,c1 = 584962500,584962551,999100000,1000002000
    pts = [(i,j) for i in range(129) for j in range(129-i)]
    def lower(t):
        return a0*t[0]+c0*t[1]
    def gap(p,q):
        x,y = q[0]-p[0], q[1]-p[1]
        return min(a0*x,a1*x)+min(c0*y,c1*y)
    pts.sort(key=lower)
    early=[t for t in pts if lower(t)<23_970_000_000]
    pair=[(41,0),(0,24)]
    assert len(early)==524 and set(pts[524:526])==set(pair)
    assert all((i,j) in early for i,j in pts if i+j<24)
    assert all((i,j) in early for i,j in pts if i+j==24 and i>0)
    # Prove internal order, each final transition to the pair and every tail gap.
    checks=[gap(p,q) for p,q in zip(early,early[1:])]
    checks += [gap(early[-1],p) for p in pair]
    checks += [gap(p,q) for p in pair for q in pts[526:]]
    assert min(checks) == 19_536_000
    assert F(min(checks),u) - F('.0195308') > F('.000004')
    print("forced",len(early),"last",early[-1],"min gap",F(min(checks),u))
    b = 20_000_000
    jets = [t for t in pts if lower(t) < 28_900_000_000]
    qdim = sum(i+j>=51 for i,j in pts)
    assert qdim==7059 and len(jets)==753 and set(pair)<=set(jets)
    assert all(t in jets for t in early)
    h = F('.01952')
    gain=(qdim-754)*h-128*F('1.584962501')+51+F('28.90')-F(218*754+51,b)
    assert gain > F('.0901') > 4*(h+F(1,b))
    assert comb(130,2)==8385
    print("imposed",len(jets),"box dimension",qdim,"net exponent >=",gain,"rank >=5")


def synthetic_count():
    b = 20_000_000
    # Length and rounding errors in the two sublevel-set counts.
    h,eps,d = map(F,('.025011','.01107','.01955'))
    assert h-eps-d < -F('.000148')
    assert 2*h-eps-2*d == -F('.000148')
    assert F('.0056')+2*h == F('.055622')
    assert F('.58496')-F('.52')==F('.06496')
    # 60 b 2^(-.000148b) + 270 L/V 2^(.055622b) < 2^(-.00014b)
    # b*2^(-.000008 b) decreases thereafter, since log(2)>1/2.
    assert 120*b < 2**int(F('.000008')*b)
    assert F('.000008')*b/2>1
    assert 540 < 2**int(F('.06496')*(b-1)-(F('.055622')+F('.00014'))*b)
    assert F(7)*F(4,3)-F(5,100)>8
    print("synthetic progression count OK")


def bands():
    r=23
    values=[p for p in range(40,55) if gcd(p,r)==1]
    assert len(values)==14 and 46 not in values
    eps=F('.000017')
    assert F('.5849625')/r-r*eps>F('.025042')>F('.025011')
    for p in values:
        assert F('.5849625')*p/r-eps>F('.9991')
        weights=[r*i+p*j for i in range(129) for j in range(129-i) if r*i+p*j<r*p]
        assert len(set(weights))==len(weights)==(r*p+r+p-1)//2
        assert all(r*i+p*j<r*p for i in range(r) for j in range(r-i))
    print("14 disjoint bands OK")


def identities():
    rng=Random(312)
    for _ in range(250):
        # Artificial positive A,B; these are not asserted to be counterexamples.
        n=rng.randrange(30,170)
        A=2**n
        v=(3**n+A-1)//A
        while gcd(v,6)!=1:
            v+=1
        e=rng.randrange((v+1)//2,3*v//4+1)
        C=A*v-e
        B=3*C
        x,y=F(A,B),F(e,C)
        R=y**7/x**12
        assert R==F(3**12*e**7*C**5,A**12)
        assert x**41/y**24==F(A**41,3**41*C**17*e**24)
        assert F(7,e)-F(5,C)>F(8,v)
        assert 1<2*A*y<2
        assert (C+A-1)//A==v and (B+2*A-1)//(2*A)==(3*v+1)//2
        k=rng.randrange(1,n//8)
        m=rng.randrange(1,n//9)
        l=2**k*3**m
        e0=(-3**n+(2**k)*(((A*v+3**n)*pow(2**k,-1,3**m))%3**m))%l
        assert (A*v-e0-3**n)%l==0
        assert e0%2==1 and e0%3!=0
        i,j=rng.randrange(36),rng.randrange(18)
        r=i//12
        assert x**i*y**j*R**r==x**(i-12*r)*y**(j+7*r)
    print("250 exact identity tests OK")


if __name__=='__main__':
    arithmetic()
    small_values()
    gap_and_dimension()
    bands()
    synthetic_count()
    identities()
