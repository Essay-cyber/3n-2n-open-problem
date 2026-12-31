"""Exact consistency tests for Waring_Signed_Interpolation_20261230.md.
Python 3.9+, standard library only. Normal mode and -O both run the checks.
"""
from fractions import Fraction as Fr
from math import comb, factorial, gcd, isqrt


def check(ok, description):
    if not ok:
        raise ArithmeticError(description)


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def add(a, b, k=1):
    return (a[0]+k*b[0], a[1]+k*b[1])


def absolute(v):
    return v if v[0] > 0 else (-v[0], -v[1])


def size2(v):
    return max(abs(v[0]), abs(v[1]))


def near(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def constants():
    check(2**158496 < 3**100000 < 2**158497, "g interval")
    gl, gu = Fr(158496, 100000), Fr(158497, 100000)
    r = 2048
    check(3*gl-3 > Fr(7,4), "lower beta")
    check(gl/2-Fr(4,3)+1/gu>Fr(89,1000), "height gap")
    check(Fr(1,200)+Fr(1,18)+Fr(3,512)+2*gu/(3*r)<Fr(67,1000),
          "fixed divisor budget")
    check(Fr(2,1000)*r>4 and Fr(15,10000)*r>3, "interpolation, root strips")
    check((3*(1-gu/2)-Fr(615,1000))*r > 14, "eta bound")
    check(7*(1+Fr(r,200))+6<gl*r/2, "two-point uniqueness")
    print("Exponent and interpolation constants OK")


def basis(A, B):
    # Multiplying the normalized coordinates by A*sqrt(B) keeps everything integral.
    def coords(w):
        j,z=w
        return B*j, A*(A*z-B*j)
    def dot(a,b):
        x,y=coords(a)
        u,v=coords(b)
        return x*u+y*v
    a,b=(1,0),(0,1)
    while True:
        if dot(a,a)>dot(b,b):
            a,b=b,a
        t=near(Fr(dot(a,b),dot(a,a)))
        if t==0:
            break
        b=add(b,a,-t)
    # Only the displayed properties of this pair are used in the tests.
    a,b=min(((a,b),(b,a),(add(b,a),a),(add(b,a,-1),a)),
            key=lambda pair:size2(coords(pair[0])))
    a=absolute(a)
    if det(a,b)<0:
        b=(-b[0],-b[1])
    x,y=coords(a)
    u,v=coords(b)
    t=near(Fr((1 if x>0 else -1)*u+(1 if y>0 else -1)*v,abs(x)+abs(y)))
    b=add(b,a,-t)
    check(det(a,b)==1 and size2(coords(a))**2<A*A*B, "short basis")
    return a,b,coords


def binomial_form(F,r,A,B,P):
    m=max(i for i,k in F)
    N=max(i+3*k for i,k in F)
    e=min(r*(i+3*k)-2*k for i,k in F)
    c=[0]*(m+1)
    for (i,k),f in F.items():
        c[i]+=f*2**(r*(i+3*k)-2*k-e)*B**(N-i-3*k)*P**k
    # Substitute j=J*x and z=(B/A)*J*(x+y/A). Square out J^m.
    h=[sum(c[i]*comb(i,t)*B**i*A**(m-i) for i in range(t,m+1))
       for t in range(m+1)]
    large=any(4*q*q > 2**((178*r*N+999)//1000)*B**m*A**(2*t)
              for t,q in enumerate(h))
    check(large, "homogeneous coefficient lower bound")
    return c,m,N,e


def val(c,w):
    j,z=w
    return sum(q*z**i*j**(len(c)-1-i) for i,q in enumerate(c))


def lagrange(c, points, w):
    s=Fr(0)
    for u in points:
        p=Fr(val(c,u))
        for v in points:
            if u!=v:
                p*=Fr(det(w,v),det(u,v))
        s+=p
    return s


FORMS=[
    {(0,1):1,(2,0):-3,(3,0):2},
    {(1,1):2,(0,1):-1,(3,0):-2,(4,0):1},
    {(0,1):1,(3,0):-1},
    {(2,1):1,(0,2):-1,(0,0):1,(1,0):-1},
    {(0,1):2,(0,0):1,(1,1):1,(1,0):-2},
    {(2,0):1,(1,0):-2,(0,0):1},
]
# The last two nonconstant Y-coefficients in the fifth form have resultant -5.
# The sixth form has a double real root. All six are primitive over Q[Y].


def test_forms(r,A,B,P,points):
    cases=0
    for index,F in enumerate(FORMS):
        c,m,N,e=binomial_form(F,r,A,B,P)
        gc=gcd(*c)
        values=[val(c,w) for w in points]
        ds=gcd(*values)
        if index<2:
            check((6,192)[index]%ds==0,"specific fixed divisor")
        check(ds>0 and (gc*factorial(m))%ds==0, "sample fixed divisor")
        check(ds<=2**(67*r*N//1000), "divisor bound")
        check(sum(abs(v//ds)<=2**((15*r*N+999)//1000) for v in values)<=m,
              "normalized count on sample")
        check(lagrange(c,points[:m+1],points[-1])==values[-1],"interpolation")
        for (j,z),value in zip(points,values):
            X=Fr(A*z,B*j)
            Y=Fr(A**3*P,4*B**3)
            result=sum(coeff*X**i*Y**k for (i,k),coeff in F.items())
            check(result*B**N*j**m==value*2**e, "integerization")
            if index==0:
                check(value==A//4*P*j**3-z*z*(3*B*j-2*A*z),"second-order form")
            if index==1:
                check(value==(2*A*z-B*j)*P*j**3-4*z**3*(2*B*j-A*z),
                      "quartic form")
            cases+=1
    return cases


def test_r(r):
    A,B=2**r,3**r
    L=2**(r//200+1)
    a,b,coords=basis(A,B)
    q=A*A*B
    x,y=coords(a)
    h=abs(x)+abs(y)
    lam=max(abs(x),abs(y))
    check(L*L*h*h>=4*q, "wide window")
    K=isqrt(L*L*q//(16*lam*lam))
    M=max(1,isqrt((L*h)**2//(16*q)))
    pair=[absolute(add(b,a,K)),absolute(add(a,b,-M))]
    check(64*abs(det(*pair))>=L*L, "large determinant")
    points=[absolute(add(b,a,k)) for k in range(9)]+pair
    check(len(set(points))==len(points), "distinct test points")
    for w in points:
        check(gcd(*w)==1 and w[0]>0 and size2(coords(w))**2<L*L*q,
              "window membership")
    # Construct both upper and lower corner witnesses. All auxiliary
    # coordinates here are scaled by sqrt(q)=A*sqrt(B).
    for sign in (-1,1):
        root=isqrt(q)
        floor_Lh=isqrt(L*L*h*h//q)
        Rlower=q//h+4*lam*isqrt(floor_Lh+1)
        Tupper=L*(root+1)-2*Rlower-root
        goal=(L-1)*root-Rlower
        w=(goal,sign*goal)
        n=near(Fr(det(coords(a),w),q)) or 1
        k=near(Fr(det(w,coords(b)),q))
        offset=0
        while gcd(n,k+offset)>1:
            offset=1-offset if offset<=0 else -offset
        corner=add((n*b[0],n*b[1]),a,k+offset)
        cx,cy=coords(corner)
        check(gcd(*corner)==1 and size2((cx,cy))**2<L**2*q, "primitive corner")
        check(min(cx,sign*cy)>=Tupper>0,"corner estimate")
    alpha=Fr(4*B**3,A**3)
    P=near(alpha)
    check(P%27!=0 and (P & -P).bit_length()-1<=r//6,"valuations")
    E=A**3*P//4-B**3
    check(1<=abs(E)<=A**3//4,"power input")
    # Polynomial identity for the order-three contact.
    for t in (-5,-1,0,1,2,3,A):
        check(t**3*(2-t)-(2*t-1)==-(t-1)**3*(t+1),"quartic contact")
    for j,z in points:
        u,v=A*z,B*j
        d,U=u-v,2*u-v
        check(Fr(12*A*z**4,U)==8*z**3+j**3*alpha-Fr(4*d**3*(u+v),A**3*U),
              "signed identity")
        check(U>0 and (U*P*j**3-4*z**3*(2*v-u))!=0, "quartic nonzero")
    # Use real lattice directions but synthetic C. No claim that the corresponding
    # phase is attained by 4*(3/2)^(3r). X,Y here are sqrt(B) times x,y.
    for C in (-16,-4,-1,0,1,4,16):
        H=[]
        Z=[]
        for j,z in pair:
            u,v=A*z,B*j
            d,U=u-v,2*u-v
            X=Fr(v,A)
            H.append(C*X**3-8*d**3)
            Z.append(C*X**3-Fr(4*d**3*(u+v),U))
            check(abs(H[-1]-Z[-1])<=24*L**4*B, "model remainder")
        X1,X2=(Fr(B*j,A) for j,z in pair)
        check(abs(X1**3*H[1]-X2**3*H[0])>=2*B**3*abs(det(*pair))**3,
              "elimination")
        check(max(map(abs,Z))**2*2**38 > L**6*B**3, "large pair lower bound")
    print("r =",r,":",len(points),"directions, 7 synthetic phases,",
          test_forms(r,A,B,P,points),"signed evaluations OK")


if __name__=="__main__":
    constants()
    for r in (2048,2049,2050,2200,2400):
        test_r(r)
