"""Exact verification for Waring_Signed_Conic_20261230.md.
Python 3.9+. No third-party packages. The 3-dimensional reduction
is only a witness finder. All claims about that point are rechecked
by integer arithmetic, independently of the reduction bound.
"""
from fractions import Fraction as R
from random import Random
from math import gcd

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def nearest(a,b):
    return (2*a+b)//(2*b)

def reduce3(rows):
    """Rank-three size reduction with Lovasz parameter 3/4. Integers only."""
    def sub(k,j,num,den):
        t=nearest(num,den)
        if t:
            rows[k]=[x-t*y for x,y in zip(rows[k],rows[j])]
    k=1
    while k<3:
        x,y,z=rows
        xx=dot(x,x)
        if k==1:
            sub(1,0,dot(x,y),xx)
            if 4*dot(rows[1],rows[1])>=3*xx:
                k=2
            else:
                rows[0],rows[1]=rows[1],rows[0]
        else:
            xy=dot(x,y)
            den=xx*dot(y,y)-xy*xy
            sub(2,1,xx*dot(z,y)-dot(z,x)*xy,den)
            sub(2,0,dot(rows[2],x),xx)
            z=rows[2]
            if 4*(xx*dot(z,z)-dot(z,x)**2)>=3*den:
                break
            rows[1],rows[2]=rows[2],rows[1]
            k=1
    return rows[0]


def center(x,q):
    return x-q*nearest(x,q)


def short_point(n):
    V=3**n//2**n+1
    d=(V&-V).bit_length()
    b=n+d
    A,B=2**(b-1),3**b
    q=3**d*(V//2**(d-1))
    U=A*q-B
    check(0<U<A and q%2==1 and (q+1)//2==B//2**b+1,"actual point")
    return V,d,b,A,B,q,U

def witness_m(n):
    V,d,b,A,B,q,U=short_point(n)
    L=2**(17*b//100)
    m=abs(reduce3([[1,L*(A%q)//q,L*(U%q)//q],[0,L,0],[0,0,L]])[0])
    c,a=center(A*m,q),center(U*m,q)
    K=(c-A*m)//q
    u=(U*m-a)//q
    return m,c,a,K,u


def exact(x,y):
    z,r=divmod(x,y)
    check(r==0,"nonintegral division")
    return z


def construct(A,B,q,w,m):
    # The paper imposes q>0, U>0, w!=0, gcd(q,w)=gcd(A,B)=1.
    U=A*q-B
    J=gcd(w,U)
    z=U//J
    c=center(A*m*pow(J,-1,q),q)
    a=center(z*m*pow(w,-1,q),q)
    k=exact(J*c-A*m,q)
    u=exact(z*m-a*w,q)
    K=k*(w//J)
    N=exact(A*u+k*z,J)
    check(q*N==z*c-A*a*(w//J),"auxiliary integer")
    check(a*K+c*u==m*N,"determinant split")
    # Original coordinate coefficients.
    D=u-c-2*a
    ell=a+c-u+K
    f=-c-K
    p=q+w
    S=A*p
    T=A*q
    check(a*S*S+c*S*B+D*S*T+f*T*B+ell*T*T==0,"point on conic")
    check(a+c+D+f+ell==0,"base point 1")
    d0,d1,d2=f*f,2*f*D-4*c*ell,D*D-4*a*ell
    check(d1*d1-4*d2*d0==16*ell*K*m*N,"discriminant split")
    check(d2+d1+d0==(K-u)**2,"D(1)")
    Y=D*S+f*B+2*ell*T
    check(Y*Y==d2*S*S+d1*S*B+d0*B*B,"signed lift")
    check(Y==(K-u)*B+D*(S-B)+2*ell*(T-B),"slope and sign")
    check((A*(a*w+u*q)==U*(c-K*R(q,w))),"second equation")
    return (a,c,u,K), (a,c,D,f,ell), (k,N,Y), (d0,d1,d2)


def witness(n, m):
    V,d,b,A,B,q,U=short_point(n)
    pars,co,aux,disc=construct(A,B,q,1,m)
    a,c,u,K=pars
    k,N,Y=aux
    height=max(map(abs,co))
    check(N*K*Y*co[-1]*disc[2]!=0,"nonsingularity, genuine quadratic")
    check(-K>0 and u>=0 and 2*abs(a)<q and 2*abs(c)<q,"centering")
    check(a==U*m-u*q and c==A*m+K*q,"two coordinates")
    check(a%(3**d)==0,"3-adic factor")
    E=(V<<n)-3**n
    theta=(1<<(d-1))*m
    check(exact(a,3**d)==m*E-u*(V>>(d-1)),"signed remainder")
    check((E<V)==(u<theta or (u==theta and a<0)),"slope criterion")
    check(E>V and u>theta,"control is not a failure")
    check(m==KNOWN and c==center(A*m,q) and a==center(U*m,q),"witness")
    check(17*A<100*U<18*A,"relative phase")
    check(17*(-K)<100*u<18*(-K),"slope")
    check(height.bit_length()*1000<529*b,"height")
    check(m**3*A*A<=64*q**4,"m threshold")
    check(max(abs(a),abs(c))**3<A*q,"both residues")
    print("true example n,b,d =", n,b,d)
    print("bit lengths (m,c,a,K,u,H) =",[x.bit_length() for x in (m,c,a,K,u,height)])
    print("signs (m,c,a,K,u,Y) =",["+" if x>0 else "-" for x in (m,c,a,K,u,Y)])
    print("smooth conic, two nonzero square roots at 0 and 1 and signed value at s")
    check(disc[0]*(sum(disc))!=0,"endpoint slopes")


def margins():
    lo,hi=R("1.58496"),R("1.58497")
    check(2**158496<3**100000<2**158497,"g")
    n0=10000
    check(1/(hi+R(2,n0))>R(".6308") and 1/lo<R(".63094"),"old index")
    check((hi-1)*(hi+R(2,n0))<1-R(1,n0),"shift size")
    check(hi-R(".6308")+R(1,n0)<R(".9543"),"q upper")
    check(R(".9543")-R(".6308")-R(".662")==-R(".3385"),"dominant term")
    check((R(".3697")-R(".3385"))*n0>10 and 289+272+34+1<1024,
          "four smaller terms")
    check(1-R(".3385")+R(5,15849)<R(".662")-R(2,15849),"M/q")
    check(1-R(".4385")+R(10,15849)<R(".6308")-R(5,15849),"large G")
    check(2*(lo-1)-1>R(".16") and n0*R(".16")>16 and 34*18==612,"M/q^2")
    check(8+n0*R("1.324")<n0*(lo-R(".1")),"small G: rational root")
    check(8+n0*R(".662")<n0*R(".663"),"height old shift")
    check(R(".529")-hi/3>R(5,n0),"height short shift")
    check((2*hi-2-2*lo/3)+R(8,n0)<R(".115"),"m threshold")
    check(lo-1-R(".42")>R(".115")*(R("1.42")+R(1,n0)),"a nonzero")
    print("exponent margins verified")


def identity_tests():
    rng=Random(613)
    hits=0
    seen=set()
    while hits<1000:
        A=rng.randint(3,1000)
        q=rng.randint(5,1500)
        w=rng.randint(1,q-1)*rng.choice([-1,1])
        U=rng.randint(1,A*q-1)
        B=A*q-U
        if gcd(q,w)!=1 or gcd(A,B)!=1:
            continue
        construct(A,B,q,w,rng.randint(1,q))
        seen.add((w>0,gcd(w,U)>1))
        hits+=1
    check(len(seen)==4,"both signs and both gcd cases")
    for _ in range(1000):
        # Synthetic tests of the threshold, including equality and both signs.
        nu=rng.randrange(10)
        L=rng.randrange(500,50000)*2+1
        V=L<<nu
        E=V+rng.choice([-1,0,1,rng.randrange(2,1000)]) if _%2 else rng.randrange(1,2*V)
        m=rng.randrange(1,50)
        a=center(m*E,L)
        u=exact(m*E-a,L)
        theta=m<<nu
        check((E<V)==(u<theta or (u==theta and a<0)), "boundary")
    print("1000 conic identities and 1000 synthetic slope tests verified")


KNOWN = 27382672652945181804046173099172789408776954497819989134990377949770029026245731195085296198139256735348537654765230291651355110484469646847619804914997233498302750651592490967605888133727949648758051782039287779383195481354788456825701373929660626170912270974300375017197352611473004897572997460189280849108947792997652737246713764453284396

if __name__=="__main__":
    margins()
    identity_tests()
    witness(10000,KNOWN)
    check(witness_m(10000)[0]==KNOWN,"reconstruction")
    print("lattice witness reconstructed")
