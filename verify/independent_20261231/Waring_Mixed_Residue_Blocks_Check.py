"""Checks for Waring_Mixed_Residue_Blocks_20261229.md, Python 3.10+.
No external dependency. All comparisons are exact, including under -O.
The theta-function bound of Lichtman and Pomerance is a stated input.
Reuses basic rational interval and two-row routines of the project's
Waring_Reciprocal_Window_Check.py, with new parameters and tests below.
"""
from fractions import Fraction as F
from math import isqrt, gcd, comb
from functools import lru_cache
from random import Random

N = 10**9


def check(test, *data):
    if not test:
        raise ArithmeticError(data)


def fl(x):
    return x.numerator // x.denominator


def basic_log(q):
    check(1 <= q <= 2)
    z = (q-1)/(q+1)
    y = z*z
    base = sum(2*z*y**i/(2*i+1) for i in range(26))
    return base, base + 2*z*y**26/(53*(1-y))


L2, U2 = basic_log(F(2))


@lru_cache(None)
def logs(x):
    q = F(x)
    check(q > 0)
    r = 0
    while q < 1:
        q *= 2
        r -= 1
    while q > 2:
        q /= 2
        r += 1
    a, b = basic_log(q)
    # Outward rounding keeps the peak computations small.
    scale = 10**22
    return (F(fl((a+min(r*L2, r*U2))*scale), scale),
            F(-fl(-(b+max(r*L2, r*U2))*scale), scale))


def root_upper(x):
    q = 10**17
    return F(isqrt(fl(x*q*q))+1, q)


def prime_budget(lam, top=200):
    total = sum(lam)
    eps = F(23, 10**9)
    gain, number = F(0), 0
    for h in range(2, top+1):
        f = [1+fl(h*z/total) for z in lam]
        if sum(f) != h+1:
            continue
        lo = max(x/y for x, y in zip(lam, f))
        hi = (total-F(3, N))/h
        if hi <= lo:
            continue
        check(lo >= total/(h+1) and lo*N > 1427)
        v = hi-lo-eps*(hi+lo)-F(195, 100)*root_upper(hi/N)
        if v > 0:
            gain += v
            number += 1
    return gain, number


def peak(lam, first):
    a, b, d = lam

    def deriv(x):
        if first:
            return a/x-b/(1-x)-d/(9-x)
        return 8*a/(1+8*x)+b/x-d/(1-x)

    low, high = F(1, 20), F(19, 20)
    check(deriv(low) > F(100, N) and deriv(high) < -F(100, N))
    for _ in range(32):
        z = (low+high)/2
        if deriv(z) > 0:
            low = z
        else:
            high = z
    args = (low, 1-low, 9-low) if first else (1+8*low, low, 1-low)
    return sum(c*logs(t)[1] for c,t in zip(lam,args)) + deriv(low)*(high-low)


def rows_at_9(j, b, d, i):
    # Integral P expanded in (-u)^r, and Q in powers of 9.
    t = j+b+d
    ell = j-1+i
    p = sum((-1)**r * 9**(d-r) * comb(ell+r,r)*comb(t+i,d-r)
            for r in range(d+1))
    q = (-1)**d*sum(comb(ell+d-r,d)*comb(b+r,b)*9**r
                    for r in range(ell+1))
    f = sum((-1)**r*comb(t+i,b-r)*comb(ell+r,r)*9**r for r in range(b+1))
    check(p == (-8)**(b+d+1)*q+9**(j+d+i)*f)
    return p, q


def integrals():
    count = 0
    for j in range(1, 12):
        for b in range(1, 13):
            for d in range(1, 10):
                p, q = rows_at_9(j,b,d,0)
                a, c = rows_at_9(j,b,d,1)
                check(p*c != q*a and (p*c-q*a) % 9**(j+d) == 0)
                count += 1
    print("two-row identities:", count)


def floor_sum(n, m, a, b):
    total = 0
    while n:
        u,a = divmod(a,m)
        v,b = divmod(b,m)
        total += u*n*(n-1)//2+v*n
        n,b = divmod(a*n+b,m)
        if n:
            a,m = m,a
    return total


def bounds():
    lam = (F(1,10), F(7,30), F(1,10))
    l3, u3 = logs(3)
    check(F('.630929') < L2/u3 and U2/l3 < F('.630930'))
    check(min(lam)/sum(lam) > F(1,6) and sum(lam) < 1)
    check(4*logs(6)[1]+4*logs(20)[1] < 20)
    g, number = prime_budget(lam, 300)
    E = -sum(x*logs(x/sum(lam))[0] for x in lam)
    U, V = [F(2,5)-(E+peak(lam, flag)-g)/l3 for flag in (True,False)]
    check(g > F('.05365776') and number == 118)
    check(U > F('.038801') and V > F('.060441'))
    check(logs(N)[1]+40 < N*l3*F('.000001'))
    print("prime intervals / lower floors x 10^8:", number,
          *(fl(z*10**8) for z in (g,U,V)))
    d = F('.1726')
    lam = (F(3,8)-d, F(1,3)-d, d)
    check(min(lam)/sum(lam) > F(1,6) and sum(lam) < 1)
    g, number = prime_budget(lam, 300)
    E = -sum(x*logs(x/sum(lam))[0] for x in lam)
    U, V = [F('.75')-(E+peak(lam, flag)-g)/l3 for flag in (True,False)]
    check(g > F('.08967082') and number == 102)
    check(U > F('.189841') and V > F('.189961'))
    print("prime intervals / lower floors x 10^8:", number,
          *(fl(z*10**8) for z in (g,U,V)))
    check(F('.0707')+F('.75')-F('.630929') < F('.18984'))
    check(F('.18996')+F('.25')-F('.630930') > F('-.1910'))
    check(F('.2696')+F('.4')-F('.630929') < F('.0388'))
    check(F('.06044')+F('.6')-F('.630930') > F('.0294'))
    for h, mod, gap in [('.0707','.25','.09'),('.2696','.6','.20')]:
        h, mod, gap = map(F, (h,mod,gap))
        check(h-(2*F('.630929')-1) < gap)
        check((h+F('.369071')-gap)*F(60,59) < F('.630929'))
        check(h-(2*F('.630929')-1) < (F('-.191') if mod == F('.25') else F('.00775')))
        for r in [F(5,6),F(1),F(60,59)]:
            z = max(F(0), (h+F('.369071')-mod)*r-F('.021'))
            cost = z+max(h*r,gap*r+F('.369071')*max(0,1-r))
            check(cost < F('.298'),r,cost)
    print("both pure-power separations and simultaneous sieve budgets passed")
    # The following inequalities have positive exponential slack for n >= N.
    J = F('.00630930')+F('.0008')
    alpha, theta, rho = F('.36907'), F('.348'), F('.4')
    check(rho+2*J-theta-alpha < F('-.3028'))
    check(rho+J-alpha-F('.03880') < F('-.00075'))
    check(rho+J-theta-F('.06044') < F('-.00133'))
    check(F('.00001')*N*l3 > 100*U2)
    check(F('.0002')*N*l3 > 20*logs(N)[1] and N >= 10**9)
    check(F('.369071')*2 < 1)
    check(F('.348') + J < alpha)
    check(alpha-theta > F('.021'))
    check(F('.30') < F('.3028')-F('.00001'))
    check(F('.4') > 1-F(3,4)/F('1.2'))
    check(F('.2')*U2 < logs(F(4,3))[0] and F('.02')*u3 < logs(F(4,3))[0])
    # Two F121 windows for both the fixed and moving numerator.
    eps = F(23,10**9)
    loss = F(0)
    for lo, hi in [(F('.326'), F('.648')), (F('.218'), F('.315'))]:
        loss += 2*(hi-lo+eps*(hi+lo)+F('1.95')*root_upper(lo/N))/(lo*logs(lo*N)[0])
    check(loss < F('.16'))
    print("F121 union bound, upper rounding x 10^6:", -fl(-loss*10**6))
    check(2*F('.648') < 2 and 1+1/F('.00019') < 6000)
    print("all analytic margins passed")


def ceildiv(a,b):
    return -((-a)//b)


def coords(n, p, w, a, t0, b0, c, tmin, tmax, bmin, bmax):
    """Return integer [u0,u1) x [v0,v1) and v == Q*u+z (mod R)."""
    Q, R, W, D = 1 << n, 3**p, 1 << w, 3**a
    J = D*W
    check(p >= a and 0 <= t0 < J and 0 <= b0 < W)
    b = b0+W*((Q*t0-b0)*pow(W,-1,D) % D)
    z = ((Q*t0-b-R*c)//D)*pow(W,-1,R) % R
    return (J, b, R, z, ceildiv(tmin-t0,J), ceildiv(tmax-t0,J),
            ceildiv(bmin-b,J), ceildiv(bmax-b,J))


def rect_count(Q, data):
    J, b, R, z, u0, u1, v0, v1 = data
    def count(v):
        return floor_sum(u1-u0,R,-Q,v-1-z-Q*u0)
    return count(v1)-count(v0)


def tests():
    rng = Random(729)
    for _ in range(300):
        n = rng.randint(5,22)
        p, w, a = rng.randint(2,6), rng.randint(1,3), rng.randint(1,2)
        Q, R, W, D = 1<<n, 3**p, 1<<w, 3**a
        J = D*W
        t0, b0, c = rng.randrange(J), rng.randrange(W), rng.randrange(D)
        x, y = rng.randint(-90,90), rng.randint(-90,90)
        X, Y = x+rng.randrange(8,160), y+rng.randrange(8,160)
        data = coords(n,p,w,a,t0,b0,c,x,X,y,Y)
        direct = sum(t % J == t0 and B % W == b0 and (Q*t-B-R*c)%(R*D) == 0
                     for t in range(x,X) for B in range(y,Y))
        check(direct == rect_count(Q,data))
    print("300 signed rectangles with prescribed residues passed")


def reduced_basis(U,V,Q,R):
    # Euclidean metric after mapping (u,v) to (u/U,v/V).
    def dot(x,y):
        return x[0]*y[0]*V*V+x[1]*y[1]*U*U
    x,y = (1,Q%R),(0,R)
    while True:
        if dot(y,y) < dot(x,x):
            x,y = y,x
        k = (2*dot(x,y)+dot(x,x))//(2*dot(x,x))
        if not k:
            check(abs(x[0]*y[1]-x[1]*y[0]) == R)
            return x,y
        y = y[0]-k*x[0], y[1]-k*x[1]


def prime_windows(n):
    arr = bytearray([1])*(n+1)
    for p in range(2,n+1):
        if not arr[p]:
            continue
        for j in range(p*p,n+1,p):
            arr[j] = 0
        if 326*n < 1000*p <= 648*n:
            yield p,9
        if 218*n < 1000*p <= 315*n:
            yield p,81


def min_residue(num,mod,cap):
    # Euclidean remainders and absolute denominators of convergents.
    # If the next denominator exceeds cap the current remainder is minimal.
    r,s = mod,num%mod
    u,v = 0,1
    while s:
        q,rem = divmod(r,s)
        if u+q*v > cap:
            return s
        u,v = v,u+q*v
        r,s = s,rem
    return 0


def all_rows(P,n):
    for mod in range(2,40):
        for num in range(1,mod+1):
            best = mod
            for cap in range(1,mod+1):
                best = min(best,cap*num%mod,(-cap*num)%mod)
                check(min_residue(num,mod,cap) == best)
    rows = 0
    num = P//3**(n-4100)
    check(num*3**(n-4100) == P)
    for i in range(4100,4921):
        for a,b,c in [(707,i//4,9),(2696,i-2*i//5,20)]:
            cap = 3**ceildiv(i*a,10000)
            bound = 3**ceildiv(i*c,100)
            check(min_residue(num,3**b << i,cap) > (bound << i),i,a)
            rows += 1
        num *= 3
    print("signed residue minima, both moduli over 821 indices:",rows)


def large_model():
    # Finite model below the analytic starting index. No pure-power failure.
    n = 4838
    Q, H = 1<<n, 3**n
    Y = H//Q+1
    p,w,a = 2*n//5,n//100,n//1250
    R,W,D = 3**p,1<<w,3**a
    J = W*D
    t0 = Y % J
    if t0 % 3 == 0:
        t0 = (t0+W)%J
    b0 = (-H)%W
    # Use a slightly shorter horizontal side with integer exponent.
    L = 3**(348*n//1000)
    x,y = Y-L,Y
    vmin,vmax = ceildiv(H,3*Q),ceildiv(2*H,3*Q)
    windows = list(prime_windows(n))
    for c in (0,1,2):
        data = coords(n,p,w,a,t0,b0,c,x,y,vmin,vmax)
        J, b, R, z, u0, u1, v0, v1 = data
        N = rect_count(Q,data)
        volume = F((y-x)*(vmax-vmin), R*J*J)
        check(N > 3**(3*n//10) and abs(N-volume)*10**6 < volume)
        e,f = reduced_basis(u1-u0,v1-v0,Q,R)
        det = e[0]*f[1]-e[1]*f[0]
        U,V = (u0+u1)//2,(v0+v1)//2-z
        k = (U*f[1]-V*f[0])//det
        l = (V*e[0]-U*e[1])//det
        passed = 0
        baseline = {}
        for h in range(k,k+10):
            for j in range(l,l+10):
                u,v = e[0]*h+f[0]*j,z+e[1]*h+f[1]*j
                t,B = t0+J*u,b+J*v
                P = Q*t-B
                check(x <= t < y and vmin <= B < vmax)
                check(t%J == t0 and B%W == b0 and P%(R*D) == R*c)
                check(0 < B*Q < P < H and t%3 and P%2)
                if gcd(t,B) > 1 or any((d*B+P)%r == 0 or (d*B+H)%r == 0
                                         for r,d in windows):
                    continue
                passed += 1
                if passed == 1 and c == 0:
                    all_rows(P,n)
                for i in range(-a,w+1):
                    s = 3**max(i,0)
                    d = 3**max(-i,0)
                    A = (P*s)//d
                    y1 = ceildiv(A,1<<(n+i))
                    y2 = ceildiv(t*s*(1<<max(-i,0)),d*(1<<max(i,0)))
                    check(y1 == y2)
                    check(((1<<(n+i))*y1-A+3**(n+i))%W == 0)
                    key = (y1 % ((1<<(w-i))*3**(a+i)),
                           ((1<<(n+i))*y1-A) % (W*3**(a+i)))
                    check(baseline.setdefault(i,key) == key)
        check(passed > 0)
        print("n=4838, cofactor",c,"raw count bit length",N.bit_length(),
              "coprime with empty windows in test square",passed,"of 100")


if __name__ == "__main__":
    bounds()
    integrals()
    tests()
    large_model()
