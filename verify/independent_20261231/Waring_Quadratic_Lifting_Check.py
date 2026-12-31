"""Exact checks for degree-14 reference lifting. No conjecture-index scans."""
from fractions import Fraction as Q
from math import factorial
from random import Random
import sympy as sp

def ln_bounds(x, terms=32):
    z=(x-1)/(x+1)
    s=2*sum((z**(2*i+1)/Q(2*i+1) for i in range(terms)),Q(0))
    e=2*z**(2*terms+1)/(Q(2*terms+1)*(1-z*z))
    return s,s+e

lo,hi=ln_bounds(Q(3,2))
l2,u2=ln_bounds(Q(2))
alpha_l,alpha_u=lo/u2,hi/l2
assert Q("0.5849625007")<alpha_l<alpha_u<Q("0.5849625008")
delta_l=Q("-0.0009"); delta_u=Q("-0.000875")
gamma_l=7*alpha_l-4+4*delta_l
gap_l=3-5*alpha_u-3*delta_u
beta=Q(".0135")
# log2(120)<7, log2(24)<5; tau/w has overhead < 13.
assert gamma_l>Q(".09113")
assert gap_l>Q(".07781")
N=(37*2560+10*23)//2+1
assert N==47476 and 14*N>7*(37*2560+10*23)
for b,growth in [(20_000_000,0),(8_000_000_000,32)]:
    assert (gamma_l-3*beta-Q(".05"))*b>2*5159+7+2*(N-1)*growth
    assert (gap_l-2*beta-Q(".05"))*b>2*5159+18+2*(N-1)*growth
# Necessary exponent sigma for f(0)!=0 is below beta throughout this window.
assert 12*alpha_u-7+7*delta_u<beta
print("Rational logarithm, exponent and layer bounds passed.")

w,v,h=sp.symbols('w v h')
rng=Random(23)
def norm(P,*vars):
    return sum(abs(c) for c in sp.Poly(P,*vars).coeffs())
# Exact resultant estimate: replacing constant row with evaluation row.
for _ in range(250):
    k=rng.choice([1,2,3]); s=rng.choice([1,2,3])
    f=sum(rng.randint(-10,10)*w**i for i in range(k))+w**k
    g=sum(rng.randint(-10,10)*w**i for i in range(s))+w**s
    z=sp.Rational(rng.randrange(1,20),20)
    L,V=norm(f,w),norm(g,w)
    eps=max(abs(f.subs(w,z))/L, abs(g.subs(w,z))/V)
    r=sp.resultant(f,g,w)
    assert abs(r)<=factorial(k+s)*L**s*V**k*eps
    # Same bound for product l1 using Mahler, checked independently in examples.
    assert norm(f*g,w)*2**(k+s)>=L*V
print("250 synthetic resultant and norm checks passed.")

# An initial irreducible quadratic 1-5w+w^2. All layers obey j == 3m (mod 7).
F0=h**14-5*h**7+1
F=F0+v*h**10+2*v**2*h**13
assert sp.Poly(w**2-5*w+1,w).is_irreducible
for _ in range(32):
    # Quotient has h-degree <= 9, congruence consistent with the reference.
    J=1+sum(rng.randint(-3,3)*v**m*h**j for m in range(6) for j in range(10) if (j-3*m)%7==0)
    G=sp.expand(F*J)
    H=G
    for m in range(9):
        layer=sp.expand(H).coeff(v,m)
        C,R=sp.div(layer,F0,h)
        assert R==0
        H=sp.expand(H-v**m*C*F)
        assert all(sp.expand(H).coeff(v,k)==0 for k in range(m+1))
    assert H==0
# Insert nondivisible first layer and inspect exact remainder.
G=sp.expand(F*(1+v*h**3)+v**2*h**6)
H=G
for m in [0,1]:
    C,R=sp.div(H.coeff(v,m),F0,h); assert R==0
    H=sp.expand(H-v**m*C*F)
assert sp.rem(H.coeff(v,2),F0,h)!=0
print("32 synthetic full lifts and first failure layer passed.")
