"""Rational certificate for the neighbor estimates. Requires Python 3.9+."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt
from itertools import product

N = 2**31
SCALE = 10**22


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def unit(x):
    require(1 <= x <= 2, 'logarithm range')
    z = (x - 1) / (x + 1)
    t = z
    a = 0
    for k in range(26):
        a += 2*t/(2*k+1)
        t *= z*z
    return a, a + 2*t/(53*(1-z*z))


L2, H2 = unit(F(2))


@lru_cache(None)
def log_iv(x):
    x = F(x)
    require(x > 0, 'logarithm sign')
    m = 0
    while x < 1:
        x *= 2
        m -= 1
    while x > 2:
        x /= 2
        m += 1
    l, h = unit(x)
    l += min(m*L2, m*H2)
    h += max(m*L2, m*H2)
    return F(l*SCALE//1, SCALE), -F(-h*SCALE//1, SCALE)


def lo(x):
    return log_iv(x)[0]


def hi(x):
    return log_iv(x)[1]


def peak(v, mode):
    # f is concave. Its tangent at the left endpoint bounds the maximum.
    a, b, d = v

    def deriv(t):
        if mode == 'P':
            return a/t - b/(1-t) - d/(9-t)
        return 8*a/(1+8*t) + b/t - d/(1-t)

    l, h = F(1,20), F(19,20)
    require(deriv(l) > 0 > deriv(h), 'bracket')
    for _ in range(32):
        m = (l+h)/2
        if deriv(m) > 0:
            l = m
        else:
            h = m
    terms = (l, 1-l, 9-l) if mode == 'P' else (1+8*l, l, 1-l)
    return sum(x*hi(y) for x,y in zip(v,terms)) + (h-l)*deriv(l)


BASE = (6958,7700,6135)
RIGHT = (7835,5317,6568)
LEFT = (9168,6159,7675)


def params(end, lam):
    return tuple(((1-lam)*a+lam*b)/100000 for a,b in zip(BASE,end))


def endpoint(end, lam, mid, mode):
    v = params(end, lam)
    a,b,d = v
    u = sum(v)
    p = tuple(x/sum(mid) for x in mid)
    require(min(p) > F(1,5), 'multinomial')
    entropy = sum(x*hi(1/y) for x,y in zip(v,p))
    g = u/2-max(v)
    require(g > F('.02') and u/2 < F('.12'), 'prime interval')
    if end == RIGHT:
        tau = lam/10
        kL = lo(F(4,3))-tau*hi(F(3,2))
        kH = hi(F(4,3))-tau*lo(F(3,2))
        rho = (1+tau)*lo(F(4,3))
        cost = tau*hi(2)
    elif end == LEFT:
        tau = 3*lam/40
        kL, kH = log_iv(F(4,3))
        rho = lo(F(4,3))+tau*lo(3)
        cost = tau*hi(3)
    else:
        kL, kH = log_iv(F(4,3))
        rho = lo(F(4,3))
        cost = 0
    cost += (1-lam)*hi(3)/20
    h = min(2*(a+d)*lo(3),rho)
    pen = kH-3*(b+d)*lo(2) if mode == 'P' else 3*(b+d)*hi(2)-kL
    return h+g-entropy-peak(v,mode)-max(0,pen)-cost


def certificate():
    # The joint case uses lambda = 0, the other two have 4 pieces each.
    for end in (BASE,RIGHT,LEFT):
        out = []
        for i in range(1 if end == BASE else 4):
            ll = F(i,4)
            rr = F(0) if end == BASE else F(i+1,4)
            mid = params(end,(ll+rr)/2)
            out.append(min(endpoint(end,z,mid,m) for z in (ll,rr) for m in 'PQ'))
        print('endpoint margins in millionths, rounded down:', [v*10**6//1 for v in out])
        require(min(out) > F('.0009'), 'analytic margin')
    # Coarse external bounds, all endpoints of prime intervals are <= .12 n.
    require(F('.35')**2 > F('.12') and 46340**2 < N, 'sqrt')
    require(2*(F('1.95')*F('.35')/46340+F('.000000023')*F('.12'))+F(2,N)
            < F('.00004'), 'theta')
    require(4*hi(20)+4*hi(5)<20, 'entropy and peak rounding')
    require((hi(N)+35)/N < F('.000001'), 'finite constants')
    require(lo(F(4,3))/hi(3) > F('.2618'), 'nonempty segments')
    require(F('.13')*hi(3)<lo(F(4,3))/2, 'table dimensions')
    # Surrogates and resolution by a distant center.
    a = lo(F(3,2))
    z = hi(F(4,3))
    loss = (F(1,10)+F(1,N))*2*hi(F(3,2))+hi(3)/N
    slack = a-z-loss-hi(2)/20
    require(slack > F('.002')+hi(8)/N, 'number of surrogates')
    require(F('.1')*hi(3)+hi(3)/N < lo(F(4,3)), 'center stability')
    require(F('.715')*a+lo(F(4,3))+a/5+
            (F('.05')-F(1,N))*lo(2) > hi(2), 'far center separation')
    require(lo(F(4,3))+a/5+(F('.05')-F(1,N))*lo(2)
            -z > F('.1157'), 'square separation')
    require(F('.002932') < (F('.8')*a-z)/hi(2)-F('.05') and
            (F('.8')*hi(F(3,2))-lo(F(4,3)))/lo(2)-F('.05') < F('.002933'),
            'width coefficient')
    require(F('.7145244354') < F('.8')-hi(2)/(20*a) and
            F('.8')-lo(2)/(20*hi(F(3,2))) < F('.7145244355'),
            'distant index coefficient')
    require(43*F('.05')+60*F('.014')+F(120,N) < 3,'primitive backward example')
    require(31*hi(2)+hi(40) < F('.002')*N, 'collision count')
    print('All rational margins passed.')


def polynomials():
    count = divs = 0
    for J,B,d in product(range(1,10), repeat=3):
        T,S,v = J+B+d,J+d,B+d+1
        G = 1
        for p in range(max(J,B,d)+1,T//2+1):
            if all(p%r for r in range(2,isqrt(p)+1)):
                G *= p
        rows = []
        for i in range(2):
            l = J-1+i
            K = factorial(T+i)//(factorial(l)*factorial(B)*factorial(d))
            P = [F(K*(-1)**(d-r)*comb(d,r)*factorial(l+d-r)*factorial(B),
                   factorial(l+d-r+B+1)) for r in range(d+1)]
            Q = [(-1)**d*comb(l+d-r,d)*comb(B+r,B) for r in range(l+1)]
            U = [(-1)**r*comb(T+i,B-r)*comb(l+r,r) for r in range(B+1)]
            require(all(not x%G for x in P+Q+U), 'common factors')
            for h in range(T+i+1):
                z = sum(Q[r]*comb(v,h-r)*(-1)**(h-r)
                        for r in range(len(Q)) if 0 <= h-r <= v)
                z += U[h-S-i] if h >= S+i else 0
                require(z == (P[h] if h <= d else 0), 'identity (8)')
            rows.append([sum(c*9**j for j,c in enumerate(poly)) for poly in (P,Q,U)])
        require(rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
                == (-1)**d*9**S*factorial(T)//(factorial(J)*factorial(B)*factorial(d)),
                'determinant sign')
        for k,h,V,D in [(3*v-2,2*S-1,7,-5),(3*v,2*S,1,1),(3*v+3,2*S+4,-3,2)]:
            w = 2**k*D-3**h*V
            a,b = max(k-3*v,0),max(3*v-k,0)
            for i,(p,q,f) in enumerate(rows):
                z = (-1)**v*2**a*D*p-2**b*w*q
                require(z == (-1)**v*2**a*9**(S+i)*D*f+2**b*3**h*V*q
                        and z%(3**min(h,2*(S+i))*G) == 0, 'identity (9)')
                divs += 1
        count += 1
    print('polynomial pairs, integer forms:', count,divs)


@lru_cache(None)
def base(n):
    Q,H = 2**n,3**n
    Y = (H+Q-1)//Q
    L,z = 0,H
    while z < Q*Q:
        L += 1
        z *= 3
    return Q,H,Y,L


def record(n,X,c,b):
    Q,H,_,L = base(n)
    s = ((H-1)//(Q*3**c)).bit_length()
    j = L-b
    M = 2**s*3**j
    Y = (X+Q-1)//Q
    A = Q*Y-X
    z = (A+M//2)//M
    a = A-M*z
    return Y,A,s,j,z,a


def relations():
    counts = [0,0,0]
    signed = [0,0]
    for n in range(30,91):
        Q,H,y,L = base(n)
        for c,b in product(range(3),repeat=2):
            for t in range(1,9):
                # The last two numerators force A_n = 1, and the last A_{n+t} = 3^t.
                for X in (H, Q*y-1, 2**(n+t)*(y+2)-1):
                    Y,A,s,j,z,a = record(n,X,c,b)
                    p,B,u,l,Z,d = record(n+t,3**t*X,c,b)
                    D = 2**t*p-3**t*Y
                    signed[int(a < 0)] += 1
                    cases = [(n-s,j,d-3**t*a,s,2**(u-s)*3**(l-j)*Z-3**t*z)]
                    if z == 0:
                        cases.append((n-u,l,d-3**t*A,u,Z))
                    else:
                        cases.append(None)
                    if Z == 0:
                        cases.append((n-s,j+t,B-3**t*a,s,-z))
                    for i,case in enumerate(cases):
                        if case is None:
                            continue
                        k,h,w0,r,V = case
                        w,rem = divmod(w0,2**r)
                        require(not rem and 2**k*D-w == 3**h*V, 'signed transfer (6)')
                        counts[i] += 1
    print('transfer equations I, II, III:',counts, 'nonnegative and negative:',signed)


def ceil_div(a,b):
    return -((-a)//b)


def family():
    trials = classified = records = squares = coll = close = 0
    for n in range(40,601):
        Q,H,Y,L = base(n)
        T = ceil_div(n,10)
        K,B = T+base(n-T)[3],n//20
        M,D = 3**K,2**B*3**K
        a0 = Q*Y%M
        a0 += M*(((-H-a0)*pow(M,-1,2**B))%2**B)
        full = [Q*Y-a for a in range(a0,(H-1)//Q+1,D)]
        short = [X for X in full if 2*Q*(Q*Y-X) > H]
        g = ((Y-1)*D//Q).bit_length()-1
        if g < 0:
            continue
        w = ((8*H-1)//(Q*D)).bit_length()
        floorblock = lambda X:(Y**2-ceil_div(X*X,Q*Q))//2**g
        blocks = [floorblock(X) for X in full]
        require(len(set(blocks)) == len(full) and all(0 <= x < 2**w for x in blocks)
                and ((floorblock(H) in blocks) == (H in full)), 'square record')
        squares += len(full)
        p,q,u = D,Q,0
        while p < q:
            p *= 3
            q *= 2
            u += 1
        zz = [ceil_div(3**u*X,2**(n+u)) for X in set(full+[H])]
        require(len(set(zz)) == len(zz), 'distant injection')
        for X in short:
            require(0 < Q*Y-X < Q and (X-H)%D == 0, 'CRT')
            if Y%3:
                for v in range(-T,T+1):
                    m = n+v
                    Qm,Hm,Ym,Lm = base(m)
                    Xm = X*3**max(0,v)//3**max(0,-v)
                    require(Xm%3**Lm == 0 and (Xm-Hm)%2**B == 0, '(13)')
                    if (Q*Y-H)*3**T < Q:
                        require(ceil_div(Xm,Qm) == Ym, '(14)')
                        close += 1
                    records += 1
                    if not v or (v<0 and -43*v+120>3*n) or (v>0 and (v+4)*10>n):
                        continue
                    *_,a = record(m,Xm,2,0)
                    # Small n is just a sign/control test; the theorem begins at 2^31.
                    classified += int(abs(a)*Qm > Hm)
        if short:
            r = max(0,u-4)
            vec = [tuple(ceil_div(3**max(0,v)*X,2**(n+v)*3**max(0,-v))
                         for v in range(-T,r+1)) for X in short]
            bound = 1+r+T+1+3*(len(short)-1)*F(3**r*D,2**r*Q)
            require(len(set(vec)) <= bound, '(17)')
            coll += len(vec)-len(set(vec))
        trials += 1
    print('family sizes tested, square records, local coordinates, distant collisions:',
          trials,squares,records,coll)
    print('small local misses at c=2,b=0 (diagnostic only):',classified)
    print('true centers in conditional branch (14):',close)


def center_controls():
    total = 0
    for y in range(1,151):
        for T in range(1,13):
            for v in range(-T,T+1):
                p = 3**max(0,v)*2**max(0,-v)
                q = 3**max(0,-v)*2**max(0,v)
                for d in (3**T+1, 10*3**T):
                    require(ceil_div((y*d-1)*p,d*q) == ceil_div(y*p,q),
                            'conditional stability including integer endpoints')
                    total += 1
    print('synthetic center controls:',total)


if __name__ == '__main__':
    certificate()
    polynomials()
    relations()
    family()
    center_controls()
