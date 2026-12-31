"""Exact checks for Waring_Local_Branches_20261230.md, Python 3.9+.
No conjectural failing index is used or generated.
"""
from fractions import Fraction as F
from math import comb, gcd, factorial
from random import Random


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def horner(p, x):
    s = 0
    for a in reversed(p):
        s = s*x + a
    return s


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j * a * det([r[:j]+r[j+1:] for r in rows[1:]])
               for j,a in enumerate(rows[0]))


def margins():
    n0 = 30000
    lo, hi = F('1.58496'), F('1.58497')
    require(2**158496 < 3**100000 < 2**158497, 'log bound')
    require((lo-F('.6308')) > 0 and F('.6308')*(hi+F(2,n0)) < 1, 'shift')
    l = 128
    N = (l+1)*(l+2)//2
    require(N == 8385 and N*3**l < 2**216, 'total height')
    for i in range(l+1):
        for j in range(l-i+1):
            if i+2*j <= 9:
                require(N*comb(l,i+j)*comb(i+j,j) <= 2**60, 'jet bound')
    m = F('.025')+F(60,n0)
    al, ah = lo-1, hi-1
    require(m == F('.027'), 'budget')
    require(216+1+(F('.025')+ah-F('.6308'))*n0 < -300, 'small lambda')
    require((2*al-1-6*m)*n0 > 22, 'integer upper bound')
    require((2-hi-5*m)*n0 > 10, 'integer nonvanishing')
    require((al-m-2*(F('.8')-al))*n0 > 10, 'tiny beta excluded')
    require((al-7*m)*n0 > 25, 'resultant')
    require((2*al-1-6*m)*n0 > 230, 'margin in bits')
    require((2*F('.892')-3*ah-m)*n0 > 4, 'first interval')
    require((al-4*m-F('.46'))*n0 > 10, 'nearest root')
    require(216+8+(F('.025')+4*(2*ah-F('.985'))-2*al)*n0 < -1, 'high tail')
    require((3*F('.985')-5*ah-m)*n0 > 80, 'second interval')
    require(2-lo+m < F('.443') and 2-hi-m-F(2+2+2,n0) > F('.3878'), 'E')
    require((F('.025')*(N-1-268)-l*hi)*n0 > (4*N).bit_length(), 'rank')
    require((al-2*m)*n0 > 225, 'weighted tail')
    require(2**16*7 < 2**20, 'integer constant')
    print('Exact logarithmic, Taylor, rank and scale margins OK')


def elimination():
    rng = Random(20261230)
    for step in range(1500):
        # Roots of a linear or split quadratic. Synthetic rational inputs
        # exercise the identity, not the analytic hypotheses of the theorem.
        r = rng.randint(1,40)
        p = rng.randint(1,100)
        t = gcd(p,r)
        p,r = p//t,r//t
        rho = F(p,r)
        b0 = rng.randint(1,70)
        b1 = 0 if step%3 == 0 else rng.randint(1,70)
        P = [-p*b0, r*b0-p*b1, r*b1]
        D = P[1]+2*P[2]*rho
        require(D.denominator==1 and D and horner(P,rho)==0, 'rational derivative')
        m = 2+step%2
        R = [rng.randint(-80,80) for _ in range(m+1)]
        A = 1 << rng.randint(6,20)
        U = 2*rng.randrange(1,A//2)+1
        q = rng.randint(10,5000)
        Q = F(A*q-U,A)
        theta = A/Q
        beta = U/theta
        delta = beta-rho
        J = r**m*(A*D*rho**2-U*(q*D*rho+horner(R,rho)))
        require(J.denominator == 1, 'cleared integer')
        require((J-A*D*r**(m-2)*p**2) % U == 0, 'divisibility')
        err = horner(P,beta)+horner(R,beta)/Q
        rhs = (rho*P[2]*Q*delta**2 + rho*(horner(R,beta)-horner(R,rho))
               -delta*horner(R,rho)-rho*Q*err-rho*D*beta**2/Q)
        require(J==r**m*theta*rhs, 'eliminant identity')
        a,b = rng.randint(1,99),rng.randint(1,99)
        poly = [a*p*p, -2*a*p*r, a*r*r]
        other = [-b*p, b*r-p, r]
        rows = [poly+[0],[0]+poly,other+[0],[0]+other]
        require(det(rows)==0, 'shared root')
        shifted = [row[:] for row in rows]
        for row in shifted:
            row[0] = horner(row,beta)
        require(det(shifted)==det(rows), 'column replacement')
        rows[2][0] += 1
        rows[3][1] += 1
        for i,row in enumerate(rows):
            shifted[i] = [horner(row,beta)]+row[1:]
        require(det(rows)!=0 and det(shifted)==det(rows),'coprime resultant')
    print('1500 cleared identities and paired resultant checks OK')


def coordinates():
    rng = Random(341)
    for _ in range(300):
        A = 2**rng.randint(5,12)
        q = rng.randint(10,200)
        U = 2*rng.randrange(A//2)+1
        Q = F(A*q-U,A)
        beta = U*Q/A
        X,Y = 1/Q, beta/Q**2
        require(1+X+Y==(q+1)/Q and 1+Y==q/Q, 'point')
        i,j = rng.randint(0,9),rng.randint(0,9)
        terms = {}
        for a in range(i+1):
            for b in range(i+j-a+1):
                terms.setdefault(a+2*b,0)
                terms[a+2*b] += comb(i,a)*comb(i-a+j,b)*beta**b
        require(sum(v/Q**k for k,v in terms.items())==(1+X+Y)**i*(1+Y)**j,
                'weighted expansion')
    print('300 exact coordinate changes OK')


if __name__ == '__main__':
    margins()
    elimination()
    coordinates()
