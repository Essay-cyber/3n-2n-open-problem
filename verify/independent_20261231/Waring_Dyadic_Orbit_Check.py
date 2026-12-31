"""Exact certificates for Waring_Dyadic_Orbit_20261230.md.
Python 3.9+, standard library. No floating point arithmetic.
The external analytic input is Broadbent et al., Theorem 1, Table 15.
"""
from fractions import Fraction as F
from math import comb, gcd, isqrt
from functools import lru_cache

# First 12 rows reproduced from Waring_Dyadic_Tradeoff_Check.py.
EXTRA = [(230,230,285,285,155453,145851,18388),
         (309,291,389,367,196843,171756,19301)]
DATA = """353 313 454 403 218232 179276 18796
379 317 500 418 230029 179365 21334
401 328 535 437 240197 182756 21609
420 338 565 455 248876 185771 21662
434 343 589 466 255052 186877 22218
445 349 607 476 259986 188605 22474
459 347 638 483 265587 186602 23932
500 320 758 485 279859 171616 34019
550 375 821 560 302983 190031 25680
568 375 866 572 309615 188183 27144
595 377 936 593 319499 186092 28026
625 375 1025 615 329776 181905 30323"""
ROWS = [tuple(map(int, line.split())) for line in DATA.splitlines()]
BASE = 2**31


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def local_log(x):
    # Bounds log x, 1<=x<=2, by the series for 2*atanh((x-1)/(x+1)).
    require(1 <= x <= 2, "log input")
    t = (x-1)/(x+1)
    u, value = t, F(0)
    for i in range(22):
        value += 2*u/(2*i+1)
        u *= t*t
    return value, value+2*u/(45*(1-t*t))


L2, U2 = local_log(F(2))


@lru_cache(None)
def log_bounds(x):
    x = F(x)
    require(x > 0, "positive")
    k = 0
    while x < 1:
        k -= 1
        x *= 2
    while x >= 2:
        k += 1
        x /= 2
    lo,hi = local_log(x)
    return lo+min(k*L2,k*U2), hi+max(k*L2,k*U2)


def log2_upper(terms):
    upper = sum(c*log_bounds(x)[int(c>0)] for c,x in terms)
    return max(upper/L2, upper/U2)


def frac(x):
    return x-x//1


def prime_lower(s,t):
    # Prime intervals p/m in (a,b] versus exact cells in y=m/p.
    h=s+t
    edges={F(0),F(100)}
    for f in (s,t,h,1-s,1+t):
        edges.update(F(i)/f for i in range(1,int(100*f)+1))
    edges=sorted(edges)
    loss=F(55,100000)
    gain=F(0)
    kept=0
    for a,b in zip(edges,edges[1:]):
        y=(a+b)/2
        if frac(h*y)<frac(t*y) and frac(h*y)+frac((1-s)*y)>=1:
            require(a>0, "finite")
            value=(1-loss)/a-(1+loss)/b
            if value>0:
                gain+=value
                kept+=1
    return gain/F(69315,100000),kept


def certificate():
    require(U2<F(69315,100000), "log 2")
    require(log_bounds(10**7)[0]>16 and F(84725,10**7)/16<F(55,100000),
            "theta input")
    require((BASE//2000)*1000//100>10**7,"prime argument")
    require(2**158496<3**100000<2**158497,"log_2 3")
    require(F(-2,BASE)>=F(-1,1000),"initial interval")
    worst_p=worst_q=F(1)
    for k,(i,j,ru,rv,ep,eq,eg) in enumerate(ROWS):
        s,t,u,v=F(i,1000),F(j,1000),F(ru,10000),F(rv,10000)
        A,B,G=F(ep,100000),F(eq,100000),F(eg,100000)
        require(0<s<1 and 0<t and s+t<=1 and 0<u<F(1,3) and 0<v<F(1,15),"domains")
        require(9*(1+t)*(1+u)**2>(1-s)*(1+9*u)**2,"P circle")
        require(9*(1-s)*(1+v)**2>(1+t)*(1+9*v)**2,"Q circle")
        require(log2_upper([(1+t,1+9*u),(s-1,1+u),(-s,u)])<A,"P upper")
        require(log2_upper([(1+t,1-v),(s-1,1-9*v),(-t,v)])<B,"Q upper")
        gain,kept=prime_lower(s,t)
        require(gain>G,"common primes")
        low=3*(s+t)/2-1
        top=F(3*sum(ROWS[k+1][:2]),2000)-1 if k+1<len(ROWS) else F(59,100)
        require(low<top,"partition")
        dp=3*(s+t)+G-A
        dq=(3*(s+t)+G-B)/2-top-F(15,100)
        worst_p=min(dp,worst_p)
        worst_q=min(dq,worst_q)
        require(dp>=F(105,100000) and dq>=F(765,10**6),"slacks")
        require(3*(s+t)+G-B<2,"rounding loss")
        print("row",k+1,"intervals",kept,"margins",dp,dq)
    # m>n/2-1000, log2(4m)<=n/10^6 for n>=2^31; check at left endpoint.
    require(BASE>10**6*33 and L2*BASE>10**6,"linear log majorant")
    require(worst_p*(F(1,2)-F(1000,BASE))>F(1,2500)+F(1,10**6)+F(3201,BASE),
            "P remainder")
    require(worst_q>F(1,10**6)+F(2001,BASE),"Q remainder")
    print("exact table and exponent margins OK",worst_p,worst_q)

def pade(m,s,t):
    d=s+t
    p=[comb(d-i,t)*comb(m+t,i) for i in range(s+1)]
    q=[(-1)**i*comb(d-i,s)*comb(m-s+i-1,i) for i in range(t+1)]
    return p,q


def derivative(f,shift):
    return [(i+shift)*x+((i+1)*f[i+1] if i+1<len(f) else 0)
            for i,x in enumerate(f)]


def at8(f):
    z=0
    for x in reversed(f):
        z=8*z+x
    return z


def test_polys():
    for m in range(5,38):
        for s,t in ((m//2,m//3),(m//2,m-m//2)):
            p,q=pade(m,s,t)
            d=s+t
            coeff=[(p[i] if i<=s else 0)-sum(comb(m,i-j)*q[j]
                   for j in range(min(i,t)+1)) for i in range(d+2)]
            require(not any(coeff[:-1]) and coeff[-1]!=0,"order")
    for s,t,*_ in ROWS+EXTRA:
        p,q=pade(1000,s,t)
        p1,q1=derivative(p,-1000),derivative(q,0)
        common=gcd(*p,*q)
        # Only tests divisibility at this toy scale, never uses the prime
        # counting theorem for m=1000.
        for b in range(11,1500):
            if any(b%j==0 for j in range(2,isqrt(b)+1)):
                continue
            if (s+t)%b<t%b and (s+t)%b+(1000-s)%b>=b:
                require(common%b==0,"local divisibility")
        P,Q,U,V=map(at8,(p,q,p1,q1))
        require((P-9**1000*Q)%8**(s+t+1)==0,"contact")
        require((U-9**1000*V)%8**(s+t)==0,"derivative")
        require(P*V-U*Q!=0,"independence")
    print("66 coefficient pairs and 14 degree-1000 input tests OK")



def extra_rows():
    for row,target in zip(EXTRA, (F(525,10000),F(137,1000))):
        i,j,ru,rv,ep,eq,eg=row
        s,t,u,v=F(i,1000),F(j,1000),F(ru,10000),F(rv,10000)
        A,B,G=F(ep,100000),F(eq,100000),F(eg,100000)
        require(0<u<F(1,3) and 0<v<F(1,15) and s+t<1,"radii")
        require(9*(1+t)*(1+u)**2>(1-s)*(1+9*u)**2,"circle P")
        require(9*(1-s)*(1+v)**2>(1+t)*(1+9*v)**2,"circle Q")
        require(log2_upper([(1+t,1+9*u),(s-1,1+u),(-s,u)])<A,"P")
        require(log2_upper([(1+t,1-v),(s-1,1-9*v),(-t,v)])<B,"Q")
        cert,count=prime_lower(s,t)
        require(cert>G,"prime contribution")
        x=3*(s+t)+G-A
        y=3*(s+t)+G-B
        require(x*(F(1,2)-F(1000,BASE))>F(1,2500)+F(1,10**6)+F(3201,BASE),"residue P")
        require(y*(F(1,2)-F(1000,BASE))>target+F(1,10**6)+F(1,BASE),"residue Q")
        print("additional row",i,j,"cells",count,"half margins",x/2,y/2)


def atminus9(coeff):
    z=0
    for x in reversed(coeff):
        z=-9*z+x
    return z


def reverse():
    # p-adic congruence at -9, separate from the +8 bounds
    f=F(1,2)
    u=F(57,1000)
    alpha=log2_upper([(1+f,1+8*u),(-f,1-u),(-f,u)])
    beta=log2_upper([(1+f,1+u),(-f,1-8*u),(-f,u)])
    require(alpha<F(2922,1000) and beta<F(2626,1000),"reverse circles")
    loss=F(55,100000)
    g=sum((1-loss)/(i+F(2,3))-(1+loss)/(i+1) for i in range(20))/(2*F(69315,100000))
    require(g>F(519,1000),"symmetric prime estimate")
    nmin=2*BASE
    M=F(1819,10000)
    require(M*nmin/40>10**7,"reverse theta")
    require((F(316992,100000)-F(2403,1000))*M>F(3825,100000)+F(11,1000)+F(1,10**6)+F(1,nmin),"left term")
    require((F(316992,100000)-F(2107,1000))*M>F(18025,100000)+F(1,10**6)+F(1,nmin),"right term")
    for m in (10,26,50,100,200,1000):
        p,q=pade(m,m//2,m//2)
        pp,qq=derivative(p,-m),derivative(q,0)
        P,Q,U,V=map(atminus9,(p,q,pp,qq))
        require((P-8**m*Q)%9**(m+1)==0 and (U-8**m*V)%9**m==0,"reverse contact")
        require(P*V-Q*U!=0,"reverse determinant")
        for t,num in ((P,2922),(U,2922),(Q,2626),(V,2626)):
            require(abs(t)<4*m*2**((num*m+999)//1000),"reverse sample size")
    print("reverse contact, size bounds, prime intervals OK")


def transfer():
    n=2*BASE
    g0,g1=F("1.58496"),F("1.58497")
    r0,r1=F(".63092"),F(".63094")
    a=F(".00025")
    require(1/g1>r0 and 1/g0+F(1,n)<r1,"m/n")
    require(g0-1-g1/n>F(".58495"),"R")
    require(r0*n>=BASE and r0/F(2500)>a and F("1.59")*r0>1,"old rows")
    require(F(".436")>F(".69")*r1 and F(".578")>F(".9")*r1,"new rows")
    require(F(".58495")-F(".85")*r1>F(".0486"),"early shifts")
    require(F(".58495")+F(".137")*r0-1>F("-.329"),"middle shifts")
    require(F(".58495")+F(".0525")*r0-1>F("-.382"),"late shifts")
    require(1-r1-F(".329")>F(".038")+F(".002"),"middle margin")
    require(F(".422")-F(".382")==F(".04"),"late margin")
    require(F(".002")*n>1 and log2_upper([(1,F(".767"))])<-F(".382")-a-F(1,n),
            "distance base")
    require(F(".546")+F(".038")+a+F(1,n)<F(".58470"),"small shift difference")
    require(min(F(".546")/3,(1-r1-a/F("1.58496"))/2)-F(2,n)>F(".1819"),"large shift M")
    require(max(F(0),F(".56425")-3*(1-r1-a/F("1.58496"))/2)+F(6,n)<F(".011"),"padding")
    print("range inclusions, orbit exponents, and conditional base OK")


def examples():
    # Real orbit identities. No claim about the truth of a tiny-phase hypothesis.
    tests=0
    for n in [12,31,54,97,191,300,521,1023,2048,4096]:
        x=F(3**n,2**n)
        m=0
        while 3**m<2**n:
            m+=1
        R=3**(n-m)
        V=(x.numerator+x.denominator-1)//x.denominator
        E=2**n*V-3**n
        for j in sorted({0,n-m,n-m+1,422*n//1000,564*n//1000}):
            for a in (1,5,7,11,17):
                L=n-j
                v=(a*2**j*V+R//2)%R-R//2
                require((a*E-2**L*v)%R==0,"signed transfer")
                K=(a*E-2**L*v)//R
                require((K+a*3**m)%2**L==0,"quotient congruence")
                y=F(2**j*a,R)*x
                require(y==F(a*3**m,2**L),"pure power identity")
                tests+=1
    print(tests,"real orbit identities OK")



def canonical_tests():
    # Small artificial windows, not asymptotic examples. Compare the exact
    # set union to the lifted primitive decomposition including even factors.
    trials=0
    for p in (10,11,12):
        R=3**p
        for U in (3,6,11,18):
            for J in (1,2,3,4):
                B=[max(8,2**(j+1)) for j in range(J+1)]
                raw=set()
                for j in range(J+1):
                    for u in range(1,U+1):
                        g=gcd(u,R)
                        small=R//g
                        inv=pow((u//g)*2**j,-1,small)
                        for v in range(-B[j],B[j]+1):
                            if v%g or (v//g)%3==0:
                                continue
                            x=(v//g)*inv%small
                            raw.update(x+small*i for i in range(g))
                normalized=set()
                count=0
                for h in range(J+U.bit_length()):
                    C=U//2**max(h-J,0)
                    D=B[min(h,J)]
                    for a in range(1,C+1):
                        if gcd(a,6)>1:
                            continue
                        for b in range(-D,D+1):
                            if not b%3 or (h and b%2==0) or gcd(a,b)>1:
                                continue
                            g=1
                            while 3*g*a<=C and 3*g*abs(b)<=D:
                                g*=3
                            small=R//g
                            y=b*pow(2**h*a,-1,small)%small
                            count+=g
                            normalized.update(y+i*small for i in range(g))
                require(raw==normalized,"canonical union")
                require(len(raw)==count,"disjoint sample")
                trials+=1
    print(trials,"finite lifted class tests OK")

if __name__=="__main__":
    certificate()
    extra_rows()
    test_polys()
    reverse()
    transfer()
    examples()
    canonical_tests()
