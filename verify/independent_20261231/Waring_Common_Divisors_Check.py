"""Integer verification for Waring_Common_Divisors_20261230.md, Python 3.9+."""
from math import gcd, lcm, isqrt
from itertools import zip_longest
from fractions import Fraction as Fr

# Coefficients of homogeneous forms, ordered by increasing degree of u.
ROWS = {
    1: ((-1, 2), (2, -1), (-1, -1), (-1, 1, -1)),
    2: ((352000, -581520, 228153), (715339, -1312299, 595593),
        (352000, 474480, 595593), (352000, -229520, -716706, 595593)),
}
ROOTS = [(8, 9), (80, 81), (-550, 817)]


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def form(f, u, v):
    return sum(c*u**i*v**(len(f)-1-i) for i, c in enumerate(f))


def mul(f, g):
    a = [0]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            a[i+j] += x*y
    return tuple(a)


def sub(f, g):
    return tuple(x-y for x, y in zip_longest(f, g, fillvalue=0))


def outside6(x):
    x = abs(x)
    require(x > 0, 'zero in outside6')
    for p in (2, 3):
        while x % p == 0:
            x //= p
    return x


def polynomial_tests():
    for i, (U, S, K, F) in ROWS.items():
        require(sub((0, 0, 0)+S, U) == mul((-1, 3, -3, 1), K), 'cubic contact')
        require(sub((0, 0, 0)+S, (0,)+U) == mul((0, -1, 1), F), 'fixed points')
        if i == 1:
            res = U[1]*S[0]-U[0]*S[1]
        else:
            res = ((U[2]*S[0]-U[0]*S[2])**2 -
                   (U[2]*S[1]-U[1]*S[2])*(U[1]*S[0]-U[0]*S[1]))
        require(abs(res) == (3 if i == 1 else 10877095327117671), 'resultant')
    f = (1,)
    for a, b in ROOTS:
        f = mul(f, (-a, b))
    require(f == ROWS[2][3], 'three factors')
    c, e = Fr(8, 9), Fr(80, 81)
    require((2-c-e-c*e)/(1+c+e-2*c*e) == Fr(-550, 817), 'third root')
    require(2**158496 < 3**100000 < 2**158497, 'log2(3)')
    require(2**46 * 3**(5*683) < 2**(4096+2*683), 'n=2048 endpoint')
    print('4 polynomial identities, 2 resultants, forced third root and log bounds OK')


def direction(r):
    # Last continued fraction convergent with denominator at most floor(J).
    # Bounds are checked exactly afterwards. No floating point or grid search.
    M = isqrt(4**r // 3**r)
    a, b = 3**r, 2**r
    p0, p1, q0, q1 = 0, 1, 1, 0
    while b:
        k, rem = divmod(a, b)
        if k*q1 + q0 > M:
            break
        p0, p1, q0, q1 = p1, k*p1+p0, q1, k*q1+q0
        a, b = b, rem
    z, j = p1, q1
    require(0 < j <= M and gcd(j, z) == 1, 'direction denominator')
    require((2**r*z-3**r*j)**2 < 3**r, 'direction accuracy')
    return z, j



C0 = 473113
require(C0 == 73*6481, 'constant')
require(all(p%k for p in (73,6481) for k in range(2, isqrt(p)+1)), 'prime exceptions')
for pos in (0, 1):
    linear = mul((121113,-122480), ROWS[1][pos])
    require(sub(ROWS[2][pos], linear) == (C0, -2*C0, C0), 'module decomposition')


def merge_three(mods, rs):
    m = mods[0]*mods[1]*mods[2]
    x = sum(a*(m//p)*pow(m//p, -1, p) for p, a in zip(mods, rs) if p > 1)
    return x % m


def data(n,z,j,h,main=False):
    r=(n+2)//3
    rho=3*r-n
    Q,H=2**n,3**n
    E=Q*h-H
    u,v=2**r*z,3**r*j
    d=u-v
    Z=2**(n-r)*h*j-3**(n-r)*z
    require(gcd(z,j)==1 and d and Z and h%3 and E, 'input')
    if main:
        require(abs(E)<Q and j*j*3**r<=4**r and d*d<3**r, 'Dirichlet pair')
    h6,e6,z6=map(outside6,(h,E,Z))
    A,B=gcd(h6,z**3),gcd(e6,d**3)
    Y=gcd(h6,z)*gcd(e6,d)
    C,R=A*B,lcm(h6,e6,z6)
    a,b,c=h6//A,e6//B,z6//Y
    require(gcd(h6*e6,z6)==Y==gcd(z6,z*d), 'overlap')
    require(R==C*a*b*c and gcd(a,b)*gcd(a,c)*gcd(b,c)==1, 'partition')
    require(gcd(B,a)==gcd(A,b)==gcd(C//Y,c)==1, 'inverse')
    W=3**rho*h*j**3-2**rho*z**3
    DD,MM,NN,parts=[],[],[],[]
    for i,row in ROWS.items():
        U,S,K,F=[form(f,u,v) for f in row]
        D=3**rho*h*j**3*U-2**rho*z**3*S
        require(Q*D==3**rho*E*j**3*U-d**3*K, 'signed')
        require(2**(n-r)*D==3**rho*j*j*Z*U-z*d*F, 'linear')
        M=lcm(gcd(h6,z**3*S),gcd(e6,d**3*K),gcd(z6,z*d*F))
        terms=gcd(a,S),gcd(b,K),gcd(c,F)
        N=terms[0]*terms[1]*terms[2]
        require(M==gcd(D,R)==C*N, 'factorization')
        DD.append(D); MM.append(M); NN.append(N); parts.append(terms)
    D1,D2=DD
    M1,M2=MM
    N1,N2=NN
    require(D1 and D2 and W, 'nondegenerate test')
    require(D2==(121113*v-122480*u)*D1+C0*d*d*W, 'two generators')
    require(outside6(gcd(D1,d*d*W))==C==outside6(gcd(D1,z**3*d**3)), 'universal')
    require(outside6(gcd(D1,D2))==C*gcd(D1//C,C0), 'common factor')
    g=gcd(N1,N2)
    require(g==gcd(N1,C0) and gcd(M1,M2)==C*g, 'common factor of M')
    p,q,t=parts[1]
    U,S,K,F=[form(f,u,v) for f in ROWS[1]]
    residues=(-2**rho*(z**3//A)*S*pow(B,-1,p),
              -(d**3//B)*K*pow(Q*A,-1,q),
              -(z*d//Y)*F*pow(2**(n-r)*(C//Y),-1,t))
    x=merge_three((p,q,t),residues)
    require(x==D1//C%N2 and gcd(x,N2)==g, 'residues')
    mod=N2//g
    omega=x//g*pow(N1//g,-1,mod)%mod
    require(omega==D1//M1%mod and gcd(omega,mod)==1, 'final residue')
    dist=min(omega,mod-omega) if mod>1 else 1
    require(M1*dist<=abs(D1), 'joint bound')
    if main:
        # All inequalities with tau^(3r) are squared to keep integer arithmetic.
        P=12*2**r*z**4
        w=min(P%U,(-P)%U)
        require(gcd(P,U)==gcd(u,v) and w>0,'quartic numerator')
        require(8**r*P == 8**r*8*z**3*U+4*j**3*3**(3*r)*U-4*d**3*(u+v),
                'exact phase')
        rem=Q*w-2**(2-rho)*3**rho*j**3*abs(E)*U
        require(rem<=0 or rem**2 * 4**(3*r) < (12*Q*U)**2*3**(3*r),'phase bound')
        require(abs(D1)*2**(2-rho)%U in (w,U-w),'signed representative')
    return C,g,mod,dist,parts, Y


def main():
    polynomial_tests()
    # (3/4)^1/2 * 2^(-1/5) > (753/1000) * 2^(1/1000)
    require(3**500 * 1000**1000 > 2**1201 * 753**1000,'target base')
    require(64*753**2>18*1000**2,'target constants')
    require(24**10 * 3**(15*2048) < 2**(24*2048),'error term')
    results=[]
    for r in (171,172,174,200,256,342,683,684,1366,2048,2050,4096):
        z,j=direction(r)
        for rho in (0,1,2):
            n=3*r-rho
            if n<512: continue
            h0=3**n//2**n
            for h in (h0,h0+1):
                if h%3:
                    row=data(n,z,j,h,True)
                    results.append(row)
                    if n==598 and h==h0+1:
                        require(row[0:4]==(1,1,37,17), 'upper example')
                    if n==2049 and h==h0:
                        require(row[0:4]==(1,1,1463,194), 'lower example')
    print(len(results), 'adjacent samples;', sum(t[3]>1 for t in results), 'strict CRT gains')

    # Deliberately force repeated powers, both exceptional primes, and two primes
    # where the factor from Z overlaps the h,E factors. h is NOT adjacent.
    n,r,j=512,171,1
    Q,H=2**n,3**n
    v=3**r
    def crt(pairs):
        m=1
        for p,_ in pairs: m*=p
        return sum(a*(m//p)*pow(m//p,-1,p) for p,a in pairs)%m,m
    pairs=[(5**3,5**2),(7**3,v+7**2),(73,2*v),(6481,-v),
           (11**2,11),(1367**2,v+1367)]
    z,m=crt([(p,a*pow(2**r,-1,p)) for p,a in pairs])
    z+=(v//2**r-z)//m*m
    u=2**r*z
    h,_=crt([(3,1),(5**6,0),(7**6,H*pow(Q,-1,7**6)),(73,0),
             (6481,H*pow(Q,-1,6481))]+[(p,H*u*pow(Q*v,-1,p)) for p in (121,1367**2)])
    C,g,mod,dist,parts,Y=data(n,z,1,h)
    require(g==C0 and C%(5**6*7**6*11*1367)==0 and Y%(5**2*7**2*11*1367)==0,'overlap test')
    require(parts[1][2]%(11*1367)==0,'remaining Z powers')
    print('Synthetic repeated powers and both common primes checked; g =',g)


if __name__ == '__main__':
    main()
