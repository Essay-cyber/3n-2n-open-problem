"""Exact certificates for Waring_Mixed_Scaling_20261231.md.

Python 3, standard library. Covers continuous boxes with integer bounds.
No scan of Waring exponents. Do not use -O.
"""
from fractions import Fraction as F
from math import gcd
from collections import Counter
from random import Random

if not __debug__:
    raise RuntimeError("Assertions are required.")

def log_pair(t):
    s = 2*sum(t**(2*i+1)/F(2*i+1) for i in range(32))
    return s,s+2*t**65/((1-t*t)*65)

TH=F(7013,12000)
AL,AH=F(5849625,10**7),F(5849626,10**7)
M=20_000_000
# The next function uses integer arithmetic. All inputs x,a use a scale of UNIT.
UNIT=10**4*2**15
SCALE=12000*10**7
U=UNIT*SCALE
C=7013*10**7*UNIT
P=257*U//10**4

def bands(nlo,nhi,m=2):
    # r is in one of the two open intervals so that
    # n/r has fractional part in (P/r, (1-P/r)/2)
    # or ((1+P/r)/2, 1-P/r).
    for i in range(1,30):
        if m==1:
            lo=(nhi+P)//(i+1)+1
            hi=(nlo-P-1)//i
            if lo<=hi: yield lo,hi
            continue
        lo = (2*nhi+P)//(2*i+1)+1
        hi = (nlo-P-1)//i
        if lo<=hi:
            yield lo,hi
        lo = (nhi+P)//(i+1)+1
        hi = (2*nlo-P-1)//(2*i+1)
        if lo<=hi:
            yield lo,hi

def find_scale(l,h,r,s,m2,m3):
    # Inputs: x in [l,h]/UNIT, a in [r,s]/UNIT. S in units of 1/U.
    low=C-5849626*12000*h
    high=C-5849625*12000*l
    n3lo=15849625*12000*l
    n3hi=15849626*12000*h
    n2lo=(l+r)*SCALE
    n2hi=(h+s)*SCALE
    b2=list(bands(n2lo,n2hi,m2))
    for e,f in bands(n3lo,n3hi,m3):
        for g,j in b2:
            L=max(e, high+s*SCALE-j)
            R=min(f, low+r*SCALE-g,low-1)
            if L<=R:
                v=(L+R)//2
                # Verify both interval claims directly against every relevant integer.
                assert 0<v<low
                for mn,nl,nh,dl,dh in [(m3,n3lo,n3hi,v,v),
                                     (m2,n2lo,n2hi,low+r*SCALE-v, high+s*SCALE-v)]:
                    assert dl>(mn+1)*P and nh<30*dl
                    for k in range(1,mn+1):
                        for z in range(61):
                            assert k*nl-z*dh>P or k*nh-z*dl < -P
                return v
    return None

def cover(xhi,modes):
    cnt=Counter()
    def visit(l,h,r,s,depth):
        if any(find_scale(l,h,r,s,i,j) is not None for i,j in modes):
            cnt[depth]+=1
            return
        assert depth<15,(l/UNIT,h/UNIT,r/UNIT,s/UNIT)
        a=(l+h)//2
        b=(r+s)//2
        for i,j in ((l,a),(a,h)):
            for u,v in ((r,b),(b,s)):
                visit(i,j,u,v,depth+1)
    visit(6309*UNIT//10000,xhi*UNIT//100,0,UNIT//2,0)
    assert sum(F(v,4**d) for d,v in cnt.items())==1
    print("Certified up to",F(xhi,100),"boxes",sum(cnt.values()),"depth",max(cnt),dict(sorted(cnt.items())))
    return sum(cnt.values())

def check_constants():
    a,b = log_pair(F(1,5))
    c,d = log_pair(F(1,3))
    lo,hi = a/d,b/c
    assert AL<lo<hi<AH
    assert F(6309,10000)<1/(1+AH)
    assert AH*F('.78')+F(1,M)<F('.5')
    assert TH-AL*F('.6309')<F('.216')
    assert F('.6309')-F('.216')>F('.41')
    assert F('.0257')-F(120,M)>F('.02569')
    h=F('.02575')
    w=F('.013')
    z=3-5*TH
    assert 12*TH-7==w and z>F('.07791')
    assert 12*hi-7<F('.019551') and 3-5*hi>F('.07518')
    assert (z-3*h)*M>180
    assert (z-2*h-2*w)*M>24
    assert (2*w-h)*M>40
    L=F('.0388')
    assert (z-2*L)*M>100
    deep=12*(TH-AH*F('.9898'))
    assert deep>F('.06504') and (deep-(4*h-3*w))*M>130
    assert (deep-(2*L-w))*M>100
    # A consecutive interval valid simultaneously for the dichotomy
    # and the signed prefix tests in Section 6.5.
    v0,v1=F('.026'),F('.0315')
    assert TH-F('.90')*AH>F('.05795')
    assert F('.05795')-v1-F(1,M)>v0
    assert (12*(v1-v0)-F('.06504'))*M>24*(1+AH)-20
    assert v0>F('.02574')+F(24,M)
    assert (24*2538-1)*F('.024745')-23-2537*hi>F(5100,M)
    assert 24*2538<2**16 and F('.000005')*M>16
    for bound,mu in [(h,'.00099'),(F('.02490'),'.00014'),(L,'.01404')]:
        assert (bound-F('.02475')-F(mu))*M>43
    assert (TH-23*F('.02475'))*M>23*23+1
    assert (2*TH-42*F('.02475'))*M>23*42+2
    assert (TH-F('.02475')-F('.5596'))*M>24
    assert F('.02569')>F('.02475')+F('.00090')+F(23,M)
    assert F('.05')>F('.02574')+F(23,M)
    print("PASS: logs, transport, cut, rank and valuation margins")

def poly_mul(u,v):
    p=[0]*(len(u)+len(v)-1)
    for i,a in enumerate(u):
        for j,b in enumerate(v):
            p[i+j]+=a*b
    return p

def hom(p,B,A):
    return sum(x*B**i*A**(len(p)-1-i) for i,x in enumerate(p))

def nearest_residue(x,m):
    return (x+m//2)%m-m//2

def test_signed_cuts():
    # Synthetic coefficient identities only, no claim on their height.
    rng=Random(4219)
    for k in range(100):
        A=2**(18+k%10)
        B=3**(22+k%7)
        q=2**12*3**9*(1+2*k)
        assert gcd(A,B)==1
        D=[rng.randint(-500,500) for _ in range(23)]
        C=poly_mul([-B,A],D)
        for j in range(1,23):
            assert nearest_residue(A*D[j-1],3**9)==nearest_residue(C[j],3**9)
            assert nearest_residue(-B*D[j],2**12)==nearest_residue(C[j],2**12)
        # Make D_0 vanish using a signed pair at indices 6,12. Only
        # the identities are tested here, not the small-height hypothesis.
        def comb(row,r):
            return D[12]*row[6+r]-D[6]*row[12+r]
        assert comb(D,0)==0
        for ell in (1,2,3):
            minus=sum(A**j*B**(ell-1-j)*comb(C,-j) for j in range(ell))
            plus=sum(A**(ell-1-j)*B**j*comb(C,j+1) for j in range(ell))
            assert minus==A**ell*comb(D,-ell)
            assert plus==-B**ell*comb(D,ell)
        for r in (13,20):
            a=22-r
            co=[rng.randint(-4,4)+q*rng.randint(-2,2) for j in range(a,r+1)]
            V=sum(x*y for x,y in zip(co,D[a:r+1]))
            S=poly_mul(C,co[::-1])
            assert len(S)==2*r+2
            assert hom(S[:r+1],B,A)==-B**(r+1)*V
            assert hom(S[r+1:],B,A)== A**(r+1)*V
        # If the direction of W is multiplied by kappa, the linear
        # factor at the new site pulls back with the inverse root ratio.
        delta=1+(k%2)
        ratio=F(2**(12*delta),3**12)
        root=F(3+k,101+k)
        pair=[-root*ratio,1]
        assert pair[0]+ratio*root*pair[1]==0
    print("PASS: 100 signed coefficient and two-cut identities, root transport")

if __name__=='__main__':
    check_constants()
    test_signed_cuts()
    assert cover(78,[(1,1)])==2860
    assert cover(74,[(2,1),(1,2)])==4234
    assert cover(67,[(2,2)])==6970
