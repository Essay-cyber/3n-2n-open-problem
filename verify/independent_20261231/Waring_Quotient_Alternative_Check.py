"""Exact arithmetical checks for Waring_Quotient_Alternative_20261231.md.

Python 3.10+ standard library. Run without -O.
The detector can be run on individual data. The examples are deliberately
scaled or synthetic. They are not tests of the conjecture at large n.
"""
from fractions import Fraction as F
from random import Random
from math import gcd

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def ln_bounds(t):
    a = 2*sum(t**(2*i+1)/(2*i+1) for i in range(32))
    return a, a+2*t**65/(65*(1-t*t))


def verify_constants():
    a, b = ln_bounds(F(1,5))
    c, d = ln_bounds(F(1,3))
    lo, hi = a/d, b/c
    b0 = 20_000_000
    assert 12*lo-7-7*F('.0009') > F('.01325')
    # Existence with x-deg <= 2537, y-deg <= 23.
    p = 24*2538
    assert (F('.024745')*(p-1)-23-2537*hi)*b0 > 2*2537+17
    assert p < 2**16 and F('.000005')*b0 > 16
    cases = [('-0.000875','.02575','.077812','.013426','.00055','.00099'),
             ('0.0001','.02490','.074887','.020251','.00017','.00014')]
    for delta,h,c1,s1,loss,extra in cases:
        delta,h,c1,s1,loss,extra = map(F, (delta,h,c1,s1,loss,extra))
        assert 3-5*hi-3*delta > c1
        assert 12*hi-7+7*delta < s1
        assert (F('.02650')-h)*b0 > 10
        assert (c1-h-2*s1)*b0 > 80
        assert (c1-3*h)*b0 > 32
        # Cumulative overhead for the three parts of the count in Section 6.
        assert (c1-3*h-loss)*b0 > 140
        assert (c1-2*h-s1-loss)*b0 > 140
        assert (lo+delta-F('.5')-3*h-loss)*b0 > 140
        assert (h-F('.02475')-extra)*b0 > 43
        assert (h-F('.02475'))*b0 > 2583+4
        assert 1000*(b0+1) < 2**35
        # Direct check for monotonicity: log2(1+1/b) <= 2/b.
        assert min(c1-3*h-loss,c1-2*h-s1-loss,
                   lo+delta-F('.5')-3*h-loss) > F(2,b0)
        # Test precision transfer, and the rank-3 first-vector estimate.
        assert F(78,1000) > 3-5*lo+3*F('.0009')
        assert 4*(1+(2+F(1,64))**2) < 25
        assert 5+F(9,64) < 10
        assert 2*F('.01325') > h
    assert (F('.02575')-F('.025')-F('.00048'))*b0 > 5159+43
    assert (F('.02575')-F('.025'))*b0 > 5159+2583+4
    for n,lower in [(19,F('.0178')),(38,F('.0366'))]:
        assert ((n-1)*F('.00099')-lower)*b0 > (n-1)*(2+n.bit_length())+n.bit_length()
    print('PASS: rational log bounds, row counts, height and sparsity budgets')


def rnd(n,d):
    assert d > 0
    return (2*n+d)//(2*d)


def gram(B):
    """Exact integral Gram data, G[i][j] = mu_ij * G[j][j] for i>j."""
    n = len(B)
    G = [[0]*n for _ in B]
    for i in range(n):
        for j in range(i+1):
            z = sum(a*b for a,b in zip(B[i],B[j]))
            for k in range(j):
                num = z*G[k][k]-G[i][k]*G[j][k]
                den = G[k-1][k-1] if k else 1
                z,r = divmod(num,den)
                assert not r
            G[i][j] = z
    return G


def det3(M):
    (a,b,c),(d,e,f),(g,h,i) = M
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def reduce3(last):
    """Integer LLL. The first three columns track all row transformations."""
    B = [[32*int(i==j) for j in range(3)]+[last[i]] for i in range(3)]
    G = gram(B)
    i = 1
    while i < 3:
        for j in reversed(range(i)):
            if 2*abs(G[i][j]) <= G[j][j]:
                continue
            c = rnd(G[i][j],G[j][j])
            B[i] = [x-c*y for x,y in zip(B[i],B[j])]
            for k in range(j+1):
                G[i][k] -= c*G[j][k]
        if 4*(G[i][i]*(G[i-2][i-2] if i>1 else 1)+G[i][i-1]**2) >= 3*G[i-1][i-1]**2:
            i += 1
        else:
            B[i],B[i-1] = B[i-1],B[i]
            G = gram(B)
            i = max(1,i-1)
    G = gram(B)
    assert abs(det3([v[:3] for v in B])) == 32**3
    for i in range(3):
        assert all(2*abs(G[i][j]) <= G[j][j] for j in range(i))
        assert sum(x*y for x,y in zip(B[i][:3],last)) == 32*B[i][3]
        if i:
            assert 4*(G[i][i]*(G[i-2][i-2] if i>1 else 1)+G[i][i-1]**2) >= 3*G[i-1][i-1]**2
    return B[0]


def vprime(n,p):
    assert n
    v = 0
    while n%p == 0:
        n //= p
        v += 1
    return v


def detector(A,B,U,H):
    """Given the pure-power parameters and a positive odd U, return E or R.

    This function deliberately accepts synthetic U. A caller interpreting the
    answer for the conjecture must check U=Aq-B and all window hypotheses.
    """
    assert A>0 and B>0 and U>0 and U%2
    X, Y = A**12, B**5*U**7
    T, S = B**2*U**3, A**5
    L = [rnd(32*X**j*S, Y**j*T) for j in range(3)]
    row = reduce3(L)
    z = [u//32 for u in row[:3]]
    if sum(x*x for x in row) > (160*H)**2:
        return 'R',z
    assert sum(map(abs,z)) <= 9*H
    N = z[0]*Y*Y+z[1]*X*Y+z[2]*X*X
    assert abs(N)*S <= 10*H*T*Y**2
    nonzero = [i for i,v in enumerate(z) if v]
    if len(nonzero)>1 and 10*H<min(X,B**5):
        start, stop = min(nonzero), max(nonzero)
        f = z[start:stop+1]
        content = gcd(*f)
        f = [x//content for x in f]
        d = len(f)-1
        integer = sum(f[i]*X**i*Y**(d-i) for i in range(d+1))
        assert integer and vprime(integer,2)==vprime(f[0],2)
        assert vprime(integer,3)==vprime(f[-1],3)
        assert abs(integer)*S*X**start <= 10*H*T*Y**(d+start)
    return 'E',z


def root7(n):
    x = 1 << ((n.bit_length()+6)//7)
    while True:
        y = (6*x+n//x**6)//7
        if y>=x:
            assert x**7<=n<(x+1)**7
            return x
        x = y


def scaled_test():
    # b is deliberately smaller than the theorem threshold.
    b = 40000
    A, B, H = 1<<b, 3**b, 1<<1030
    q = B//A+1
    low = q//(1<<36)+1
    ordinary = (5*low//4)|1
    N = (B**5*(3*low//2)**7)//(A**12)
    special = root7((N*A**12)//(B**5))|1
    for U,expected in ((ordinary,'R'),(special,'E')):
        assert q <= U<<36 and U<<35 <= q
        assert U != A*q-B
        outcome,z = detector(A,B,U,H)
        assert outcome == expected
        print('scaled synthetic test:',outcome,'coefficient bit lengths:',
              [abs(x).bit_length() for x in z])


def mul(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def hom(c,B,A):
    d = len(c)-1
    return sum(a*B**i*A**(d-i) for i,a in enumerate(c))


def evalx(c,q):
    v = 0
    for x in reversed(c):
        v = v*q+x
    return v


def split_tests():
    rng = Random(2319)
    for k in range(100):
        b = rng.randint(4,34)
        A, B = 2**(b-k%2),3**b
        q = B//A+1
        assert gcd(A,B)==1
        total = [0]*42
        v = 0
        for _ in range(1+k%3):
            D = [rng.randint(-100,100) for _ in range(23)]
            C = mul([-B,A],D)
            assert hom(C,B,A)==0
            for j in range(23):
                assert hom(C[:j+1],B,A)==-B**(j+1)*D[j]
                assert hom(C[j+1:],B,A)==A**(23-j)*D[j]
            coefs = [evalx([rng.randint(-2,2) for _ in range(4)],q)
                     for _ in range(19)]
            v += sum(a*d for a,d in zip(coefs,D[2:21]))
            total = [a+b for a,b in zip(total,mul(C,list(reversed(coefs))))]
        assert hom(total[:21],B,A)==-B**21*v
        assert hom(total[21:],B,A)== A**21*v
        # Artificial cancellation involving the two extreme included indices.
        D = [rng.randint(-100,100) for _ in range(23)]
        L = [D[2]]+[0]*17+[-D[20]]
        W = mul(mul([-B,A],D),L)
        assert hom(W[:21],B,A)==hom(W[21:],B,A)==0
    # Weight-layer arithmetic for every possible cap; use the cap 20 or 23.
    for r in [20,23]:
        for residue in range(7):
            j = r-(r-residue)%7
            jp = r-(r-residue-3)%7
            assert jp-j in (-4,3)
            assert j<21 or jp-j==-4
    print('PASS: 100 joint cut tests, including cancellation and both endpoints')


if __name__=='__main__':
    verify_constants()
    split_tests()
    scaled_test()
