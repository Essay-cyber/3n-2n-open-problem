"""Independent arithmetic checks for Waring_Tangent_Directions_20261230.md.
Python 3.9+, standard library only. Run without -O. Small examples are not
counterexamples to the conjecture, nor tests of the large-b hypotheses.
"""
from fractions import Fraction as F
from math import comb, factorial, gcd
from random import Random

al, ah = F(".5849625007"), F(".5849625008")
b0 = 20_000_000
h = F(".025")
zlo = F("-.0009")
zhi = -zlo


def log_interval(x):
    t=F(x-1,x+1)
    s=sum(2*t**(2*i+1)/(2*i+1) for i in range(40))
    return s,s+2*t**81/(81*(1-t*t))


def gap(v,upper):
    # Largest allowed u in a fixed row, relative to the initial term.
    u=min((1-al)*v/al,(1-ah)*v/ah)//1
    assert max((1-al)*v/al,(1-ah)*v/ah) < u+1
    assert abs(u)<=17 and 2*abs(u)+3*abs(v)<=103
    gap=min(v-(v+u)*a-v*delta for a in (al,ah) for delta in (zlo,upper))
    return u,gap


def rows():
    l2,u2=log_interval(2)
    l3,u3=log_interval(3)
    assert al < l3/u2-1 < u3/l2-1 < ah
    for v in range(-23,24):
        if not v:
            continue
        u,g=gap(v,zhi)
        if v==-7:
            assert u==-5 and g>F(".01325")
        elif v==17:
            assert u==12 and g>F(".02078")
            assert gap(v,F(".0006"))[1]>F(".02588")
        elif v in (-14,-21):
            assert 7*u==5*v and g>F(".02649")
        else:
            assert g>F(".04663")
    configurations=0
    for r in range(1,24):
        for j in range(r+1):
            assert not (j>=7 and r-j>=17)
            for v in range(-j,r-j+1):
                if not v:
                    continue
                u,g=gap(v,zhi)
                if r<=11 and j>=7 and v!=-7:
                    assert g>F(".07248")
                if 7*u==5*v:
                    continue
                if 7<=j<=13:
                    assert gap(v,F(".0005"))[1]>F(".05063")
                if (7<=j<=13 and r-j<10) or 14<=j<=20:
                    assert gap(v,F(0))[1]>F(".07518")
                configurations+=1
    print("row gaps and leading-polynomial positions:",configurations,"OK")


def costs():
    b=b0
    k=h+F(5159,b)
    assert 24*2561<2**16
    assert 17*2560+12*23<2**16 and 4*2560<2**14
    assert k+F(103,b)-F(".02649")<-F(".001")
    assert k+F(103,b)<F(".02588")
    assert k+F(119,b)-F(".04663")<-F(".021")
    assert k+F(119,b)-F(".07248")<-F(".047")
    assert 1-ah-zhi-F(3,b)>F(".41")
    assert F(12,7)-F(29,17)==F(1,119)
    assert factorial(46)<2**200 and factorial(62)<2**300
    assert F(200,b)+23*(2*k+F(14+5,b))<2*al
    assert F(300,b)+62*k<1+al
    for r,lg,extra,goal in ((11,al,200,".0026"),(31,1+al,300,".0005")):
        assert (lg-F(extra,b))/r-2*k-F(14,b)>F(goal)
    assert F(".0001")*b>5
    assert 2*k+F(104,b)<F(".05063")
    assert 3*h+F(3*5159+105,10**8)<F(".07518")
    print("all uniform height margins and the two projection thresholds OK")


# Sparse bivariate integer polynomials, keys (x-degree, y-degree).
def clean(f):
    return {ij:v for ij,v in f.items() if v}


def val(f,x,y):
    return sum(c*x**i*y**j for (i,j),c in f.items())


def derivative(f,d):
    out={}
    for (i,j),v in f.items():
        if (i,j)[d]:
            out[(i-(d==0),j-(d==1))]=v*(i,j)[d]
    return out


def polar(f,a,c):
    return clean({(i,j):v*(c*i-a*j) for (i,j),v in f.items()})


def convert(J):
    D=max(i+j for i,j in J)
    out={}
    for (i,j),coef in J.items():
        r=D-i-j
        for k in range(i+1):
            for l in range(r+1):
                key=k+j+r-l,l
                out[key]=out.get(key,0)+coef*comb(i,k)*comb(r,l)*(-1)**l
    return clean(out)


def change_to_L(f):
    new={}
    for (i,j),c in f.items():
        for k in range(j+1):
            key=i+j-k,k
            new[key]=new.get(key,0)+c*comb(j,k)*(-1)**k
    return clean(new)


def samples():
    rng=Random(71517)
    for _ in range(200):
        b=rng.randrange(6,40)
        A,B=2**(b-1),3**b
        q=B//A+1
        q+=1-q%2
        p=q+1
        U=A*q-B
        assert U%2==q%2==1
        y=F(U,A)
        L=F(B,A)
        s,t=F(A*p,B),F(A*q,B)
        J={}
        for _ in range(10):
            i,j=rng.randrange(4),rng.randrange(4)
            d=rng.randrange(2)
            h=rng.choice((-5,-1,1,2,3))
            for key,w in (((i+d,j+1-d),B),((i,j),-A*(p if d else q))):
                J[key]=J.get(key,0)+h*w
        J=clean(J)
        P=convert(J)
        D=max(i+j for i,j in J)
        assert max(j for i,j in P)==D-min(i+j for i,j in J)
        assert val(J,s,t)==val(P,q,y)==0
        px,py=(val(derivative(P,d),q,y) for d in range(2))
        js,jt=(val(derivative(J,d),s,t) for d in range(2))
        if py and jt:
            lam=q*px/(y*py)
            rho=-js/jt
            assert rho*(1+y+lam*F(p,q)*y)==y*(1+lam)
        a,c=rng.choice(((5,7),(12,17)))
        Q=polar(P,a,c)
        W=change_to_L(P)
        V=change_to_L(Q)
        assert val(W,q,L)==0
        for x,z in ((q,L),(3,7),(-6,5)):
            dx,dl=(val(derivative(W,d),x,z) for d in range(2))
            assert val(V,x,z)==c*x*dx+((a+c)*x-a*z)*dl
            assert val(W,x,z)==z**D*val(J,F(x+1,z),F(x,z))
        assert gcd(q**a*U**c,A**c)==1
    print("200 exact changes of variables, slope and polar checks OK")


def contacts():
    # The tangent line to x^a y^c = const at (q,U/A).
    # The integer first polar gives a second line. Both projections
    # have explicit degree-one Sylvester determinants.
    for a,c in ((5,7),(12,17)):
        for q in range(3,23,2):
            A,U=128,q+2
            B=A*q-U
            y=F(U,A)
            m,n,k=a*U,c*q*A,-(a+c)*q*U
            P={(1,0):m,(0,1):n,(0,0):k}
            Q=polar(P,a,c)
            assert val(P,q,y)==val(Q,q,y)==0
            assert val(polar(Q,a,c),q,y)!=0
            # res_y = n*(c*m*x)-(-a*n)*(m*x+k)
            x1,x0=(a+c)*m*n,a*n*k
            assert x1*q+x0==0 and x0%q==0 and x1!=0
            # P=(m+n)x-nL+k, Q=(cm-an)x+anL in the L chart.
            l1,l0=(m+n)*a*n+(c*m-a*n)*n,-(c*m-a*n)*k
            assert l1*B+l0*A==0 and l0%B==0 and l1!=0
    print("20 second-order contacts and both exact resultants OK")


def pairing():
    rng=Random(123)
    for _ in range(500):
        l,a,m,d,e=[rng.randint(-100,100) for _ in range(5)]
        w=F(rng.randrange(1,100),101)
        f=l+a*w
        g=m+d*w+e*w*w
        assert a*a*g-(a*d+e*(a*w-l))*f==a*a*m-a*l*d+e*l*l
        assert d*f-a*(m+d*w)==d*l-a*m
    print("500 linear and quadratic pairing identities OK")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    rows()
    costs()
    samples()
    contacts()
    pairing()

