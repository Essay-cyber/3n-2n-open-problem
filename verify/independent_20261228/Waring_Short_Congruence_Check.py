"""Exact checks for Waring_Short_Congruence_20261227.md, Python 3.9+.

The explicit theta estimates of Lichtman and Pomerance, Prop. 2.1, are
the external input. This script checks their use, not their proof.
"""
from fractions import Fraction as Q
from math import comb, gcd, isqrt


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def log_interval(x, steps=28):
    """Rational enclosure using the atanh series after scaling by 2."""
    x = Q(x)
    require(x >= 1, "positive logarithm argument")
    def core(y):
        z = (y-1)/(y+1)
        a = sum(2*z**(2*i+1)/(2*i+1) for i in range(steps))
        return a, a + 2*z**(2*steps+1)/((2*steps+1)*(1-z*z))
    h = 0
    while x >= 2:
        x /= 2
        h += 1
    a,b = core(x)
    c,d = core(Q(2))
    return a+h*c, b+h*d


def sqrt_upper(x):
    scale = 10**15
    return Q(isqrt((x.numerator*scale**2)//x.denominator)+1, scale)


def ceiling_decimal(x, digits=8):
    return -((-x*10**digits).__floor__()) / 10**digits


def prime_bound():
    n0 = 10**9//12
    eps = Q(23,10**9)
    total = Q(0)
    for j in range(70):
        for a,b in ((Q(3,5),Q(2,3)),(Q(4,5),Q(1))):
            u,l = 1/(j+a), 1/(j+b)
            require(n0*l>1427, "theta domain")
            total += u-l-eps*(u+l)-Q("1.95")*sqrt_upper(u/n0)
    require(total>Q(".5994"), "common prime product")
    print("log(D_n)/n >", int(total*10**8)/10**8)
    # At f=3/5 or 4/5 the fractional part of 5f is zero.
    # On each half-open interval the linear difference increases to zero.
    for a,b,c in ((Q(3,5),Q(2,3),3),(Q(4,5),Q(1),4)):
        require(5*a==c and 5*b<=c+1 and 5*b-c<=2*b-1, "carry range")


def exponents():
    n0 = 10**9//12
    m0 = 10**9
    l2,u2 = log_interval(2)
    l3,u3 = log_interval(3)
    require(l2/u3 > Q(".630929") and u2/l3 < Q(".630930"), "beta")
    lo,hi = log_interval(2**11*8*n0)
    require(lo>1 and hi/n0<Q(".000001"), "prefactor and monotonicity")
    BP = 36*Q(37,36)**5*Q(36,28)**3
    BQ = 36*Q(36,35)**3*Q(44,36)**5
    for title, base, target in (("P",BP,".2940"),("Q",BQ,".3089")):
        cost=(log_interval(base)[1]-Q(".5994")+Q(".000001"))/(12*l3)
        require(cost<Q(target), "coefficient cost "+title)
        print(title, "scaled exponent <", ceiling_decimal(cost))
    eps=Q(1,m0)
    require(Q(1,3)-4*eps>Q(".3327"), "Padé order")
    require(max(Q(".2940")+Q(".0369"),Q(".3089")+Q(".0220"))+eps
            < Q(".331"), "uniform lower bound")
    lam=Q(".000201")
    require(Q(".0001")*Q("2.004")+3*eps < lam, "linear factors")
    require(Q(1,3)+Q(5,3)*lam+eps+3*lam+eps < Q(".630929"), "real separation")
    # Apply the resultant to the linear and quadratic factors.
    require(Q(1,3)+(1+Q(5,3))*lam+eps+2*lam < Q(".630929"), "2-adic separation")
    t = Q(2,3)-Q(".630929")
    require(t+Q(26,3)*lam+3*eps < Q(".0375"), "numerator")
    require(t+Q(20,3)*lam+2*eps < Q(".0371"), "denominator")
    require(Q(2,3)-Q(".630930")-Q(22,3)*lam-eps > Q(".0342"), "denominator floor")
    require(Q(1,3)-3*lam > Q(".3327"), "depth")
    require(Q(".3089")+Q(".0342")>Q(1,3), "no direct contradiction")
    require(max(Q(".0375")+Q(".2940"),Q(".0371")+Q(".2955"))+eps
            < Q(".3327"), "sufficient improvement")
    require(Q(".3327")*2*Q(".630929")>Q(".3345")+eps, "depth gap")
    intervals=[(1,1,"1","1.385"),(3,2,"1.410","1.580"),(2,1,"1.693","2.273"),
               (3,1,"2.819","3.160"),(4,1,"3.946","4.048")]
    for a,b,left,right in intervals:
        for rho in (Q(left),Q(right)):
            h = Q(".0375")*(a+b*rho)+Q(".631")*abs(a-b*rho)
            require(h<=Q(".3326"), ("endpoint",a,b,rho))
    require(max(Q(".0096"),Q(".0024")+Q(".0023")+Q(".007")) < Q(".012"), "gamma")
    require(Q(".012")+2*Q(".0024")<=Q(".0168"), "D/gamma")
    for loss,limit,height in [(".0024",".330",".012"),(".0168",".315",".0024")]:
        require(Q(".3327")-Q(loss)>Q(limit)>2*Q(height)+eps,"reconstruction")
    print("All height, depth, reconstruction and ratio bounds passed.")


def conv(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def row_derivative(a,n):
    return [(i+1)*(a[i+1] if i+1<len(a) else 0)-(i+n)*x for i,x in enumerate(a)]


def ev(a,x):
    r=0
    for c in reversed(a):
        r=x*r+c
    return r


def polynomials():
    for n in range(1,51):
        p = [comb(2*n-i,n)*comb(3*n+i-1,i) for i in range(n+1)]
        q = [comb(2*n-i,n)*comb(5*n,i)*(-1)**i for i in range(n+1)]
        p1,q1 = row_derivative(p,4*n),row_derivative(q,0)
        prod=conv(p,[comb(4*n,i)*(-1)**i for i in range(4*n+1)])
        require(prod[:2*n+1]==q+[0]*n and prod[2*n+1]!=0,"exact order")
        det=[x-y for x,y in zip(conv(p,q1),conv(p1,q))]
        require(det[-1] and not any(det[:-1]), "nonzero monomial")
        D=1
        for r in range(2,2*n+1):
            if any(r%i==0 for i in range(2,isqrt(r)+1)):
                continue
            f=Q(n%r,r)
            if n//r<70 and (Q(3,5)<=f<Q(2,3) or f>=Q(4,5)):
                D*=r
        require(all(c%D==0 for row in (p,p1,q,q1) for c in row), "common factors")
        for a,b in ((p,q),(p1,q1)):
            require((ev(b,9)-2**(12*n)*ev(a,9))%3**(4*n)==0, "congruence")
    print("Orders, determinants, carry factors and evaluations passed for n=1..50.")


def extract_bounded(center, precision, height):
    """Recover a rational of bounded height at 3, including poles at 3."""
    require(precision>0 and height>0,"precision and height")
    center=Q(center)
    scale=1
    while center.denominator%3==0:
        center*=3
        scale*=3
    mod=3**precision*scale
    require(2*height*height<mod, "uniqueness")
    a=(center.numerator*pow(center.denominator,-1,mod))%mod
    u,v,x,y=mod,a,0,1
    while v>height:
        k=u//v
        u,v,x,y=v,u-k*v,y,x-k*y
    require(y!=0 and y%3 and abs(y)<=height and gcd(v,y)==1,"bounded reconstruction")
    f=Q(v,y)
    require((f.numerator-a*f.denominator)%mod==0,"residue")
    f/=scale
    require(f.denominator<=height, "original denominator")
    return f


def recover_parameters(R,N,S,prec1,prec2,bound1,bound2):
    """Recover b,z from the short relation, then test (10) exactly.

    R=3**k and N=(2**m*T-S)//R. The two precision arguments specify
    guaranteed lower bounds for the corresponding 3-adic valuations.
    This routine does not test the Waring inequalities.
    """
    require(N%3 and S%3 and R>1, "input units and scale")
    gamma=extract_bounded(Q(S,N*N),prec1,bound1)
    require(gamma!=0, "gamma must be nonzero")
    B=extract_bounded((gamma*N*N-S)/(R*N),prec2,bound2)
    b=B-1
    require(b*B!=0, "finite cubic")
    require(S==gamma*N*N-B*R*N+b*B*R*R/gamma, "exact compatibility")
    return b, gamma*N/R-b


def synthetic():
    # Synthetic points have no presumed connection to a Waring exception.
    cases=0
    for b in (Q(1,5),Q(-1,7),Q(7,19),Q(-5,13),Q(1,3**2),Q(-5,27)):
        for k in (25,37,49):
            for q0 in (1,5,11):
                R=3**k
                # Lift the even simple root of V mod 2. This makes 2^m
                # divide the numerator of V, as in the true short ratio.
                m=3*k
                q=R*q0
                B,C=b.numerator,b.denominator
                p=0
                for bit in range(1,m):
                    value=C*C*p*p+B*C*p*q+B*(B+C)*q*q
                    if (value>>bit)&1:
                        p += 1<<bit
                while gcd(p,q)!=1:
                    p+=1<<m
                z=Q(p,q)
                D=b*(b+1)
                U=z*z+(b-1)*z+b*b
                V=z*z+b*z+D
                require(V.numerator%2**m==0, "2-adic root")
                tau=2**m*U/V
                S,T=tau.numerator,tau.denominator
                N,rem=divmod(2**m*T-S,R)
                require(not rem and N%3 and T%3,"depth")
                gamma=U*R**2/S
                require(gamma==R*(z+b)/N,"gamma")
                require(S==gamma*N*N-(b+1)*R*N+D*R*R/gamma,"identity")
                pair=recover_parameters(R,N,S,k-3,k-6,50000,100)
                require(pair==(b,z), "full recovery")
                cases+=1
    require(cases==54, "exercise reconstruction")
    print(cases,"identities and parameter recoveries passed, including 3-adic poles.")


if __name__=="__main__":
    prime_bound()
    exponents()
    polynomials()
    synthetic()
