"""Common-parameter bounds. Python 3.9+, exact arithmetic, no index scan."""
from fractions import Fraction as Q
from itertools import product
from math import ceil

def verify(condition, description):
    if not condition:
        raise ArithmeticError(description)

def constants():
    N = 3200000000
    eps = Q(1,10000)
    verify(2**10000 > 3**6309, "log bound")
    verify(2*6000 < 3**10, "resultant prefactor")
    verify(eps + Q(7,N) < Q(".000101"), "input factors")
    verify(eps + Q(6001,N) < Q(".000102"), "output residual")
    verify(4*Q(".000101")+Q(10,N) < Q(".000405"),"separation")
    verify(Q(".6309")-Q(".000101")-6*Q(".000405")>Q(".628"),"depth")
    verify(Q(2,10000)+Q(10,N)<Q(".000201"), "height comparison")
    for a in range(1,7):
        verify((Q(".606")/a+Q(".000205"))<Q(".628")/a,"residual separation")
    h=Q(".9999")/6
    for b,c in [(Q('.6309'),Q('.627')),(Q(1),Q('.996'))]:
        verify((b-c)*h > b*Q('.000201')+Q('.000101')+Q('.000306'),"contacts")
    verify(Q('.996') + 2*Q('.627') == Q('2.25'),"degree cutoff")
    verify(2*(h-Q('.000201'))/(h+eps) >Q('1.996'), "lower ratio")
    verify(2*(h+eps)/(h-Q('.000201')) <Q('2.004'), "upper ratio")
    verify(3*(h-Q('.000201'))>Q('.49'), "smaller index")
    verify(Q(3)*Q('.000101') < Q('.00031'), "normalized coordinate")
    verify(eps + 3*Q('.00031') + Q(5,N) < Q('.0011'), "cubic height")
    verify(Q('.49')/3-Q('.000101')-Q('.00062') > Q('.16'),"large pole")
    verify(6*(Q('.000201')+eps) < Q('.002'),"index difference")

def orders():
    good={}
    for e in range(1,16):
        for p,a,b in product([1,2],repeat=3):
            if e%p:
                continue
            x=a*ceil(Q(627*e,1000*a))
            y=b*ceil(Q(627*e,1000*b))
            if max(x,y) <= e and e-p+x-a+y-b<=2*e-2:
                good.setdefault(e,[]).append(f"{p}{a}{b}")
    print("Degree -> possible (r_pole,r_zero,r_minus_one)")
    for e,opts in good.items():
        print(e, ", ".join(opts))
    verify(list(good)==[1,2,3,4,5,6,8,9,12],"degree table")
    for e in [5,8,9,12]:
        verify(good[e]==[str(1+int(e%2==0))+'22'],"equalities")
    for e in (2,3):
        verify(2*ceil(Q(627*e,1000))+e > 2*e+1 or e==3,"small quotient")

def check_normal_form():
    # The CRT remainder identity is polynomial in p,q,x. The two identities
    # for the final pair have separate degrees below 10 in b and x.
    for x,p,q in product(range(7),repeat=3):
        u=x*x+p*x+q
        verify(x*(x-1)**2 == (x-p-2)*u + ((p+1)**2-q)*x + (p+2)*q,
               "cubic remainder")
    for x,b in product(range(-5,6),repeat=2):
        u=x*x+(b-1)*x+b*b
        v=x*x+b*x+b*(b+1)
        D=b*(b+1)
        verify(x*u-D == (x-1)*v,"cubic identity")
        g=u*u*(2*(b+1)*v-x*x)
        gp=v*v*((x-1)**2+2*b*u)
        verify(gp-g==D*D,"sextic identity")
        verify(2*(b+1)*v-x*x==(2*b+1)*x*x+2*b*(b+1)*x+2*b*(b+1)**2,
               "leading relation")
        verify((b-1)**2-4*b*b==(1+b)*(1-3*b),"real discrim")
        verify(b*b-4*D==-b*(3*b+4),"2-adic discrim")
    verify(Q(32,27)-Q(8,9)**2/(4*Q(5,3))>1,"b=1/3 sign")
    # Fixed exceptional form of degree 12 and the descending cubic.
    for w in range(-7,8):
        d=3*w*w-6*w+8
        verify(27*w**4*(5*w*w-12*w+20)+1024==d*d*(15*w*w+24*w+16),
               "degree 12 quotient")
        verify(3*w*w*(3*w-2)+32==(3*w+4)*d, "degree 6 quotient")
    verify(Q(27,1024)*Q(64,5)*Q(2,3)**4>Q(1,16),"positive bound")
    for m in range(1,14,2):
        verify((-3*m*m)%8==5, "b negative valuation")
    # Checks for the Laurent elimination (section 6 of the previous note).
    def horner(x):
        v=0
        for c in [32,-288,960,-1280,-360,-408,-108]:
            v=v*x+c
        return v
    verify([horner(x)%7 for x in range(7)]==[4,4,5,1,4,5,1],"mod 7")
    print("Exact inequalities and coefficient identities passed.")

def val(x,p):
    x=Q(x)
    if not x:
        raise ArithmeticError("valuation of zero")
    a,b=abs(x.numerator),x.denominator
    v=0
    while a%p==0:
        v+=1
        a//=p
    while b%p==0:
        v-=1
        b//=p
    return v

def local_models():
    # Toy congruences only. No assumption of an actual exception.
    count=[0,0]
    for b in range(1,64,2):
        ell=val(b+1,2)
        for parity in (0,1):
            z=parity
            for i in range(1,24):
                v=z*z+b*z+b*(b+1)
                if (v>>i)&1:
                    z+=2**i
            u=z*z+(b-1)*z+b*b
            v=z*z+b*z+b*(b+1)
            verify(val(v,2)>=24, "root lift")
            rho=Q((z-1)**2+2*b*u,(z-1)**2)
            verify(val(rho,2)==(1-3*ell if parity else 0),"equation (11)")
            count[parity]+=1
    n3=0
    for num in range(-20,21):
        for den in (1,3,5,9,27):
            b=Q(num,den)
            if not b or b==-1 or 2*b+1==0:
                continue
            z=Q(1,3**18)
            D=b*(b+1)
            u=z*z+(b-1)*z+b*b
            v=z*z+b*z+D
            f=-z*u/D
            g=u*u*(2*(b+1)*v-z*z)/(D*D)
            verify(val(g,3)-2*val(f,3)==val(2*b+1,3),"equation (10)")
            n3+=1
    print("Local models: 2-adic (even, odd)",count,"3-adic",n3)

if __name__=="__main__":
    constants()
    orders()
    check_normal_form()
    local_models()
    print("No new Waring indices checked. This does not formalize the proof.")
