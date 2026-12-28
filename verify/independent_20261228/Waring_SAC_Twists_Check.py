"""Checks for Waring_SAC_Twists_20261228.md. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import isqrt
from random import Random


def require(ok):
    if not ok:
        raise ArithmeticError("check failed")


def log_bounds(x):
    z = (F(x)-1)/(F(x)+1)
    require(0 <= z <= F(1, 2))
    v = 2*sum(z**(2*i+1)/(2*i+1) for i in range(32))
    return v, v+2*z**65/(65*(1-z*z))


def bounds():
    N = 2**31
    a, b = log_bounds(2)
    c, d = log_bounds(3)
    f, g = log_bounds(F(3, 2))
    h, i = log_bounds(F(4, 3))
    # The ratios ln(n)/n, n^(-1/2), and 1/n decrease here.
    w = 31*b/N
    require(h/d > F(".2618") and i/c+1/F(N) < F(".262"))
    require(g/c < F(".3691") and g/a < F(".585"))
    require(F(1, 3)-1/F(N)-F(".262") > F(".07"))
    require(F(".07")*c > w)
    require(F(".1309")*c - b/N > b/10)
    require((F(".1309")-F(1,256))*c > b/5+2*b/N)
    require((F(".1309")-F(1,12))*c > b/16+2*b/N)
    require((1+F(".262")*N)/N * 256 < 68)
    require((1+F(".262")*N)/N * 12 < 4)
    require(31**20 > 2**99)
    require(F(".785")/20+(5*2**20+9)/F(N) < F(".042"))
    # Prime windows. Use Proposition 2.1 as stated in the note.
    require(4*(F("1.95")/isqrt(N)+F("0.000000023")) < F(".0002"))
    require(F(".218")*N >= 1427 and F(".218")*N > 3**18)
    require(18*c > 19)
    H = w + (2*b+d)/N  # ceil(log_3(4n))*ln(3)/n
    require(3*F(".1309")-5*H/c > F(".3691"))
    require(2*g-3*h/2+5*w+4*H < F(".37941"))
    require(3*w + (g-h/2+H+d/N)**2/(2*h) < F(".119"))
    require(1-F(".37941")/F(".4188") > F(".094"))
    require(F(".119")/F(".4188") < F(".285"))
    require(6*F(".4192")/(F(".218")*19) < F(".61"))
    require(f-d/3-b/20 > F(".00460"))
    require(F(".00010") > w+10/F(N))
    require(g - h/2 > F(".26"))
    require(g + (F(".131")+2/F(N))*d < a*(1-1/F(N)))
    require((g-h)/a < F(".169926") and (f-i)/b > F(".169925"))
    require((f-d/3)/b > F(".05664166") and (g-c/3)/a < F(".05664167"))
    require(F(".39")*(F(64,3)-1/F(N))-6 > 2/F(N))
    require(17*b+4*31*b < (f-i-F(".11778"))*N)
    require((f-4*w)*N > 10*b)
    require(192*128*3 < 2**17)
    print("uniform constants: PASS")


def floorlog(x, b):
    require(x >= 1)
    l, r = 0, 1
    while b**r <= x:
        l, r = r, 2*r
    while r-l > 1:
        v = (l+r)//2
        if b**v <= x:
            l = v
        else:
            r = v
    return l


def cl(x, b):
    v = floorlog(x, b)
    return v+int(b**v < x)


def grid(n, trim=False):
    q = 2**n
    x = F(3**n, q)
    J = n//3 if trim else floorlog(x, 3)
    L = cl(q/x, 3)
    if trim == 'low':
        J = L
    d = (L+2)//2
    return x, J, d, [(cl(x*3**d/3**j, 2), j)
                     for j in range(J-L, J+1)]


def row(C, X, x, k, s, j):
    """Return score and short representative. X is a multiple of 3^j."""
    m, t = 2**(s-1), 3**j
    require(s >= 2 and X % t == 0 and X % 2 and k % 2 and m*t > x)
    a = -X*pow(k, -1, m) % m
    a += m*((C-a)*pow(m, -1, t) % t)
    if 0 < a < x:
        return (1 if (k*a+X) % (2*m) == 0 else -1), a
    return 0, None


def spectrum(C, X, x, k, s, j):
    # Direct character sum in Z[zeta], using (-1)^e 5^r coordinates.
    q, D = 2**s, 3**j
    points = [z for z in range(int((C-x)//D)+1, (C-1)//D+1) if z % 2]
    if s == 2:
        return sum(1 if (k*z-X//D) % 4 == 0 else -1 for z in points)
    length = q//4
    tab = {((-1)**e*pow(5, r, q)) % q: (e,r) for e in (0,1)
           for r in range(length)}
    co = [0]*(length//2)
    e0, r0 = tab[(X//D) % q]
    for z in points:
        e, r = tab[(k*z) % q]
        for w in range(1, length, 2):
            b = (w*(r-r0)) % length
            for v in (0,1):
                co[b % (length//2)] += (-1)**(v*(e-e0) + b//(length//2))
    require(not any(co[1:]) and co[0] % length == 0)
    return co[0]//length


def row_checks():
    spec = merges = active = 0
    rng = Random(387)
    for n in range(10, 37):
        for trim in (False, True, 'low'):
            x, J, d, rows = grid(n, trim)
            Q = 2**n
            C = Q*(int(x)+1)
            for t in range(12):
                X = 3**n if t == 0 else 3**J * (2*rng.randrange(Q)+1)
                k = 2*rng.randrange(10)+1
                data = []
                for s,j in rows:
                    v, a = row(C, X, x, k, s, j)
                    if s <= 8:
                        require(v == spectrum(C,X,x,k,s,j))
                        spec += 1
                    data.append(v)
                require(data.count(-1) <= 2)
                for u, (s,j) in enumerate(rows):
                    val = 1
                    for h in range(u, len(rows)):
                        val *= data[h]
                        r = rows[h][1]
                        require(val == row(C,X,x,k,s,r)[0])
                        merges += 1
                        active += int(val != 0)
                        if 0 < h-u < d:
                            require(data[u]*data[h] == val)
    print("exact spectra, interval products, nonzero products:", spec, merges, active)


def line_checks():
    # Build planted lines with several simultaneous hits, including a
    # negative row at the upper binary precision for each k.
    total = 0
    for n in (160, 192, 240, 320):
        x, J, d, rows = grid(n, True)
        block = rows[-n//12:]
        q, r = 2**block[0][0], 3**J
        for factors in ((1,3,5,7), (3,5,7,11)):
            D = r
            for k in factors:
                D *= k
            for m in (0, q, 3*q):
                C = 2**n*(m*pow(2**n,-1,r) % r)
                for flip in (0, q//2):
                    X = r*((flip-D)*pow(r,-1,q) % q)
                    points = {}
                    for k in range(1, 12, 2):
                        for s, j in block:
                            v, a = row(C,X,x,k,s,j)
                            if v:
                                require(a*k == m*k + D)
                                points[k] = a
                                total += 1
                    require(all(k in points for k in factors))
                    u,v = factors[:2]
                    b0 = u*v*(points[u]-points[v])
                    require(b0 and all(b0 % k == 0 for k in points))
                    if u == 1:
                        for k in points:
                            if k > 1:
                                require(F(k*points[k]-points[1],k-1) == m)
    print("planted collinear row hits:", total)


def primes(n):
    return [p for p in range(2,n+1) if all(p%v for v in range(2,isqrt(p)+1))]


def controls():
    # Small, non-asymptotic samples. They do not test the uniform estimates.
    count = probes = 0
    for n in [288, 320, 352, 384]:
        x, J, d, rows = grid(n, True)
        Q, H = 2**n, 3**n
        C = Q*(int(x)+1)
        two = 2**(n//20)
        t = 3**(J+1)
        a0 = (-H) % two
        a0 += two*((C-3**J-a0)*pow(two,-1,t) % t)
        windows = [(p,1 if 326*n < 1000*p <= 648*n else 2)
                   for p in primes(n) if 326*n < 1000*p <= 648*n or
                   218*n < 1000*p <= 315*n]
        ks = [k for k in range(1, 2**(n//32)+1, 2)
              if any(k%p == 0 for p,i in windows)]
        require(ks)
        for a in range(a0, int(x)+1, two*t):
            X = C-a
            if any((a+Z//(9**i))%p == 0 for p,i in windows for Z in [H,X]):
                continue
            require((X-H) % two == 0 and X%t == 3**J)
            require(all(row(C,X,x,1,s,j)[0] == 1 for s,j in rows))
            scores = [row(C,X,x,k,s,j)[0] for s,j in rows for k in ks]
            probes += len(scores)
            if not any(scores):
                count += 1
                break
    require(count)
    print("matched controls, composite and prime twist probes:", count, probes)


def local_E(C, x, p, s, j):
    m, r = 1 << (s-1), 3**j
    require(m*r > (p+1)*x)
    e = m * ((p-1)*C*pow(m, -1, r) % r)
    if e-pow(2,s-1)*r > -x:
        e -= m*r
    return e if -x < e < p*x else None


def test_clipping():
    # Artificial C,H on a small grid. Compare all exact scores, both
    # divisibility flags and the forced-prime interval description.
    x = F(16001,2)
    rows = [(14,3), (13,4)]
    windows = [(7,1), (11,1), (13,2), (17,2), (19,2)]
    comparisons = signed = records = matching = clipped = 0
    for y0 in range(1, 163):
        C = 2**16*y0
        step = 2*81
        aa = list(range((C+81) % step, 8001, step))
        es = {(p,s,j):local_E(C,x,p,s,j)
              for p,i in windows for s,j in rows}
        raw = {}
        for a in aa:
            for p,i in windows:
                for s,j in rows:
                    v = row(C,C-a,x,p,s,j)[0]
                    e = es[p,s,j]
                    pred = 0
                    if e is not None and (a+e)%p == 0 and -e < a < p*x-e:
                        pred = 1 if (C+e)%2**s == 0 else -1
                    require(v == pred)
                    raw[a,p,s,j] = v
                    comparisons += 1
                    signed += int(v != 0)
        for A in aa:
            if (C-A)%243:
                continue
            H = C-A
            P = 1
            left,right = 0,x
            forced = []
            for p,i in windows:
                if (A+H//9**i)%p == 0 or any(raw[A,p,s,j] for s,j in rows):
                    P *= p
                    forced.append((p,i))
                    for s,j in rows:
                        e = es[p,s,j]
                        if e is None or (A+e)%p:
                            continue
                        if -e < A < p*x-e:
                            left, right = max(left,-e), min(right,p*x-e)
                        elif A < -e:
                            right = min(right,-e)
                        else:
                            left = max(left,p*x-e)
            require(left < A < right)
            clipped += int(left > 0 or right < x)
            for a in aa:
                if (C-a)%243 == 0:
                    continue
                def same_primes(data):
                    for p,i in data:
                        v0 = (A+H//9**i)%p == 0
                        if any(((a+D//9**i)%p == 0) != v0 for D in [H,C-a]):
                            return False
                        if any(raw[A,p,s,j]!=raw[a,p,s,j] for s,j in rows):
                            return False
                    return True
                require(same_primes(forced) == ((a-A)%P == 0 and left < a < right))
                if same_primes(windows):
                    matching += 1
                    require((a-A)%(2*81*P)==0 and abs(a-A)<right-left)
                records += 1
    require(signed and matching and clipped)
    print("clipping comparisons, active, records, exact copies, clipped intervals:",
          comparisons, signed, records, matching, clipped)


def boundary_checks():
    count = 0
    for n in (32, 64, 80, 200, 500, 2000):
        x, J, d, rows = grid(n,'low')
        h = cl(4*n, 3)
        if d <= 2*h:
            continue
        q = 2**floorlog(x/(96*n*n), 2)
        for s, j in rows:
            for t, i in rows:
                if abs(j-i) <= d-2*h:
                    require(2**(min(s,t)-1)*3**min(i,j) > 2*n*n*x)
                else:
                    require(2**(max(s,t)-1) % q == 0)
                count += 1
        # Both boundary orientations for equal ratios.
        for p,r in [(7,11),(13,19)]:
            for mu in (-x/100, x+x/100):
                u,v = [-(l-1)*mu if mu < 0 else x-(l-1)*(mu-x) for l in (p,r)]
                A = (u+v)/2
                require(min(A, x-A) < n*abs(u-v))
    print("boundary row pairs:", count)



if __name__ == "__main__":
    bounds()
    row_checks()
    line_checks()
    controls()
    test_clipping()
    boundary_checks()
    print("PASS")
