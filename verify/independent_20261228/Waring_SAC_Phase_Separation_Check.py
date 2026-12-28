"""Exact checks for Waring_SAC_Phase_Separation_20261228.md. Python >= 3.9."""
from fractions import Fraction as F
from math import gcd

N = 2**31


def check(cond, what):
    if not cond:
        raise ArithmeticError(what)


def log_unit(t):
    # 1 <= t <= 2. The discarded terms are bounded by a geometric series.
    check(1 <= t <= 2, "log domain")
    z = (t - 1) / (t + 1)
    y = z
    low = F(0)
    for r in range(36):
        low += 2*y/(2*r+1)
        y *= z*z
    return low, low + 2*y/(73*(1-z*z))


lo2, hi2 = log_unit(F(2))


def log_pair(t):
    t = F(t)
    check(t >= 1, "log input")
    a = 0
    while t >= 2:
        t /= 2
        a += 1
    lo, hi = log_unit(t)
    return lo + a*lo2, hi + a*hi2


def constants():
    lo3, hi3 = log_pair(3)
    loX, hiX = log_pair(F(3, 2))
    loW, hiW = log_pair(F(4, 3))
    loJ = loX/hi3 - F(1, N)
    hiJ = hiX/lo3
    loL, hiL = loW/hi3, hiW/lo3 + F(1, N)
    check(loJ-hiL > F('.107') and hiJ < F('.3691'), "table coverage")
    check(loL > F('.2618') and hiL < F('.262'), "L")
    check(1-loJ+F('.0009') < F('.632'), "tail exponent")
    check(loW/(2*hi2)-F(2, N) > F('.2075'), "minimum depth")
    check(hiX + (hiL/2+F(2,N))*hi3 + hi2/N < lo2, "maximum depth")
    check(F('.2075')-F('.00103')/lo2 > F('.206'), "cancel powers of 2")
    check(F('.00004') + (F('.0009')+F(1,N))*hi3 < F('.00103'),
          "tail height V")
    check(F('.00102')+hi2/N < F('.00103'), "tail height U")
    check(31*hi2/N < F('.00002'), "window denominators")
    kl, ku, ru = map(F, ('.008579999','.00858','.006864004'))
    check(ku-F(1,N) > kl and F(4,5)*ku+F(8,N) < ru, "K and R")
    check(kl*N > 10**7 and 2*log_pair(10**7)[1] < F('.001')*10**7,
          "factorial sum for K >= 10^7")
    check(F(1,2)-8*kl/(60*ru) < F('.333334'), "gamma")
    check(F('.6309')/2-F(1,N) > F('.3154') > ru, "distinctness")
    check(24*ku < F('.206'), "valuation")
    check(3*hi2+log_pair(N)[1] < F('.206')*N*lo2, "dependent LTE")
    check(F('.00103')/lo3+F(2,N) < F('.001'), "dependent exponent")
    for mmax, bu, c, bet in (('.632','.316001','.00103','6.62'),
                              ('1','.500001','.00088','7.08')):
        check(F(mmax)/2+F(1,N) < F(bu), "B upper bound")
        ub = F('1.501') + log_pair((ru+9*F(bu))/(2*kl))[1]
        check(ub < F(bet), "log beta")
        lb = (kl*21*lo2 - 3*31*hi2/N - ku*F(bet)
              - F('.333334')*8*(ru*2*hi3+10*(F(c)+2*hi3/N)))
        check(lb > (F('.0004067') if mmax == '.632' else F('.0004599')),
              "BBM condition")
        print("BBM m/n <=", mmax, "  log(beta) <", float(ub),
              "  margin/n >", float(lb))
    check((loJ-F('.0009')-F('.00002')/lo3)/2-F(1,N) > F('.18'),
          "two-row index")
    check(loX+(loJ-F('.0009'))*lo3 > hi2, "two-row lcm")
    check(F(3,2)*hiX-F('.00045')*lo3+F('.00001')+
          (5*hi2+2*hi3)/N < F('.608') < lo2, "two-row height")
    check(F('.107')*lo3 > F('.00102')+hi2/N, "first band unit")
    check(F('.107') < loJ-hiL and hiJ-loL+
          (F('.00102')+3*hi2/N)/lo3+F(1,N) < loL/2, "first band length")
    check(hi2/5 < loW/2, "inverse twist cutoff")
    check(F('.14384103') < loW/2 < hiW/2 < F('.14384104'), "one row")
    check(F('.43152310') < 3*loW/2 < 3*hiW/2 < F('.43152311'), "all rows")
    kl, ku, ru, bu = map(F, ('.021749999', '.02175', '.014500006', '.20753'))
    check(ku-F(1,N) > kl and F(2,3)*ku+F(12,N) < ru, "3-adic K and R")
    check(F(1,2)-12*kl/(108*ru) < F('.333334'), "3-adic gamma")
    check((loW/hi2)/2-F(1,N) > F('.2075') > ru, "3-adic lower B")
    check((hiW+2*hi3/N)/(2*lo2)+F(1,N) < bu, "3-adic upper B")
    check(loL-F(1,N) > F('.261') and 12*ku == F('.261'), "3-adic depth")
    check(F('.00073')/lo2+F(2,N) < F('.002'), "3-adic dependent case")
    check(hi3+31*hi2 < F('.261')*N*lo3, "3-adic LTE")
    ub = F('1.501') + log_pair((ru+17*bu)/(2*kl))[1]
    lb = (kl*11*lo3-ku*F('5.91')-3*31*hi2/N
          - 12*F('.333334')*(ru*2*hi2+18*(F('.00073')+2*hi2/N)))
    check(ub < F('5.91') and lb > F('.00133'), "3-adic theorem 7")
    print("3-adic log(beta) <", float(ub), " margin/n >", float(lb))
    kl, ku, ru = F('.022499999'), F('.0225'), F('.016875004')
    check(ku-F(1,N) > kl and F(3,4)*ku+F(6,N) < ru, "index K and R")
    check(F(1,2)-6*kl/(48*ru) < F('.333334'), "index gamma")
    check(loL-F('.0032') > F('.258') and
          F('.258')/2-F(1,N) > F('.1289') > ru, "index lower B")
    check(hiL/2+F(1,N) < F('.131001'), "index upper B")
    check(4*hi2/N + F('.0032')*hi3 < F('.00355'), "index coefficients")
    check(loW/hi2-F(1,N) > F('.415') and
          F('.415')-F('.00355')/lo2 > F('.405') == 18*ku,
          "index depth")
    check(F('.00355')/lo3+F(2,N) < F('.004'), "index dependent")
    ub = F('1.501') + log_pair((ru+7*F('.131001'))/(2*kl))[1]
    lb = (kl*15*lo2-ku*F('4.54')-3*31*hi2/N
          -6*F('.333334')*(ru*2*hi3+8*(F('.00355')+2*hi3/N)))
    check(ub < F('4.54') and lb > F('.0008'), "index theorem 7")
    print("index log(beta) <", float(ub), " margin/n >", float(lb))
    print("Rational constant checks passed (display only uses rounded decimals).")


def floor_log3_ratio(num, den):
    r = 0
    while den*3 <= num:
        r += 1
        den *= 3
    return r


def ceil_log2_ratio(num, den):
    return ((num-1)//den).bit_length()


def setup(n):
    H, Q = 3**n, 2**n
    J0 = floor_log3_ratio(H, Q)
    L = floor_log3_ratio(Q*Q, H)+1
    d = (L+2)//2
    return H, Q, J0, L, d


def candidate(H, Q, C, j, depth, k, h):
    # Solve the two congruences directly by CRT.
    p, q = 3**j, 2**depth
    a = C % p
    a += p*(((-h*H-k*a)*pow(k*p, -1, q)) % q)
    check(p*q*Q > H, "nonunique candidate")
    return a if 0 < a*Q < H else None


def rotations():
    cases = events = pairs = empty = 0
    for n in range(10, 18):
        H, Q, J0, L, d = setup(n)
        for J in sorted({L, J0}):
            for y in ((H+Q-1)//Q, 1, 7):
                C = Q*y
                for i, j in ((J, J), (J-L, J), (J-L, J-L+1)):
                    s = ceil_log2_ratio(H*3**d, Q*3**i)
                    for sign_bit in (0, 1):
                        depth = s-1+sign_bit
                        P = 2**(depth-1)
                        B = 3**j
                        a0 = C % B
                        if a0 % 2 == 0:
                            a0 += B
                        R = max(0, 1+(H-1-a0*Q)//(2*B*Q))
                        for k in (1, 3, 5):
                            hits = []
                            iv = pow(k, -1, P)
                            u = -(k*a0+H)//2*pow(k*B, -1, P)
                            for t in range(P):
                                h = 1+2*t
                                a = candidate(H, Q, C, j, depth, k, h)
                                z = (u-t*iv*3**(n-j)) % P
                                check(a == (a0+2*B*z if z < R else None),
                                      "rotation versus CRT")
                                events += 1
                                if a is not None:
                                    hits.append((t, a))
                            check(len(hits) == R, "cycle count")
                            if hits:
                                cyc = hits + [(hits[0][0]+P, hits[0][1])]
                                check(sum(y[0]-x[0] for x,y in zip(cyc,cyc[1:])) == P,
                                      "cyclic gaps")
                                for (t,a), (v,b) in zip(cyc,cyc[1:]):
                                    check((k*((b-a)//(2*B))+(v-t)*3**(n-j))%P == 0,
                                          "difference equation")
                                    pairs += 1
                            else:
                                empty += 1
                            cases += 1
    print("cycles, individual CRT comparisons, gaps, empty cycles:",
          cases, events, pairs, empty)


def cross_rows():
    cases = distinct = 0
    for n in range(10, 38):
        H, Q, J, L, d = setup(n)
        for C in (Q*((H+Q-1)//Q), Q, 5*Q):
            records = []
            for j in range(J-L, J+1):
                depth = ceil_log2_ratio(H*3**d, Q*3**j)-1
                for k in (1, 3, 5, 7):
                    for h in range(-15, 16, 2):
                        if gcd(k, h) != 1:
                            continue
                        a = candidate(H, Q, C, j, depth, k, h)
                        if a is None:
                            continue
                        for i, l, f, b in records:
                            U = k*f-l*h
                            if not U:
                                continue
                            check((a-b)%3**i == 0, "shared ternary residue")
                            check((k*l*(a-b)-U*H)%2**depth == 0, "elimination")
                            cases += 1
                            if a == b:
                                check(U % 2**depth == 0, "equal representatives")
                                continue
                            t, r = a-b, 0
                            while t%3 == 0:
                                t //= 3
                                r += 1
                            check(i <= r <= J and
                                  (k*l*t-U*3**(n-r))%2**depth == 0, "reduction")
                            distinct += 1
                        records.append((j, k, h, a))
    print("cross comparisons, distinct representatives:", cases, distinct)


def two_rows():
    # Small exact analogue. K and the width are selected for this finite test only.
    cases = positive = false_one = 0
    for n in range(22, 100):
        H, Q, J, L, d = setup(n)
        K = 5
        b = J-1
        a = floor_log3_ratio(3**b, K)//2
        r = ceil_log2_ratio(4*K*H, Q)
        s = ceil_log2_ratio(2*H, Q*3**a)
        check(2 <= s < r <= n and (2**(r-1)*3**b > Q), "depth order")
        for u in (1, 3, 5, 9, 13, Q-1, Q-H%Q, ((H//Q)-1)|1,
                  1 + 3**a * 2**(r-1), 1 + 3**b * 2**(s-1)):
            if u >= Q:
                continue
            # Synthetic odd numerator divisible by 3^b, with chosen error 0<u<Q.
            y = u*pow(Q, -1, 3**b) % 3**b + 3**b
            C = Q*y
            X = C-u
            left = candidate(H, Q, C, a, r-1, 1, X*pow(H, -1, Q))
            right = candidate(H, Q, C, b, s-1, 1, X*pow(H, -1, Q))
            check((left is not None and right is not None) == (0 < u*Q < H),
                  "two-row detector")
            if 0 < u*Q < H:
                check(left == right == u, "unique common point")
                positive += 1
            elif (left is None) != (right is None):
                false_one += 1
            cases += 1
    print("two rows, positive controls, isolated false positives:", cases, positive, false_one)


def synthetic():
    count = 0
    for n in range(50, 301):
        H, Q, J, L, d = setup(n)
        j = J-1
        s = ceil_log2_ratio(H*3**d, Q*3**j)
        q = 2**(s-1)
        a = (-3*3**j) % q
        if a%3 == 0:
            a += q
        b = a+2*3**j
        y = a*pow(Q, -1, 3**J) % 3**J
        C = Q*y
        X = C-a
        check(0 < a < b and b*Q < H and y%3 and X > 0 and X%3**J == 0,
              "synthetic setup")
        check((3*b+X)%2**s == 0 and (C-b)%3**j == 0, "k=3 plus")
        check(all((a+X) % 2**ceil_log2_ratio(H*3**d, Q*3**i) == 0
                  and (C-a)%3**i == 0 for i in range(J-L,J+1)), "full plus")
        count += 1
    print("synthetic full plus with a second inverse twist:", count)


def centers():
    rows = classes = differences = 0
    for n in range(40, 401):
        H, Q, J, L, d = setup(n)
        i = d+2
        s = ceil_log2_ratio(H, 9*Q)
        P = 3**L
        M = 2**s
        Y = (H+Q-1)//Q
        K = pow(Q, -1, P)
        D = {}
        for a in range((-H)%M, (H-1)//Q+1, M):
            y = (a*K-Y+P//2)%P-P//2+Y
            check(0 < a and abs(y-Y)*2 < P, "nearby center")
            check(y not in D and all((a-Q*y)%3**j == 0 and
                        (a+H)%2**ceil_log2_ratio(H*3**d,Q*3**j) == 0
                        for j in range(i,L+1)), "terminal block")
            for z, b in D.items():
                v = (a-b)//M
                check(1 <= v <= 8 and (2**(n-s)*(y-z)-v)%P == 0,
                      "3-adic elimination")
                differences += 1
            D[y] = a
            classes += 1
        check(4 <= len(D) <= 9 and any(y%3 for y in D), "center count")
        rows += 1
    print("center tests, classes, differences:", rows, classes, differences)


def transfer():
    # Test signed elimination even on non-hits using A mod (2^s 3^j).
    # The analytic large-n implication is not presumed in these small cases.
    def record(n, c, b):
        H, Q, J, L, d = setup(n)
        Y = (H+Q-1)//Q
        A = Q*Y-H
        s, j = ceil_log2_ratio(H, Q*3**c), L-b
        z, a = divmod(A, 2**s*3**j)
        check(0 <= z < 3**(c+b) and a > 0, "carry range")
        check((a*Q < H) == (candidate(H,Q,Q*Y,j,s,1,1) == a), "real hit")
        return s, j, z, a, A, Y, a*Q < H

    total = hits = propagated = 0
    for n in range(4, 165):
        for c in range(4):
            for b in range(3):
                if setup(n)[4]+c > setup(n)[3]-b:
                    continue
                s, j, z, a, A, Y, hit = record(n,c,b)
                for t in range(1, 11):
                    S, J, Z, x, B, y, other = record(n+t,c,b)
                    check(0 <= S-s <= t and 0 <= J-j <= t, "increments")
                    w, rem = divmod(x-3**t*a, 2**s)
                    u = 3**t*z-2**(S-s)*3**(J-j)*Z
                    check(not rem and w-u*3**j == (2**t*y-3**t*Y)*2**(n-s),
                          "index identity")
                    check(not (w == u == 0) or (B == 3**t*A and 2**t*y == 3**t*Y),
                          "propagation")
                    total += 1
                    if hit and other:
                        check(max(abs(w),abs(u)) < 4*3**(t+b+c), "index heights")
                        hits += 1
    # Synthetic simultaneous positive controls with exact scaling.
    for n in range(80,101):
        for t in range(1,6):
            H, Q, J, L, d = setup(n)
            for c in (1,2,3):
                s = ceil_log2_ratio(H,Q*3**c)
                S = ceil_log2_ratio(H*3**t,Q*2**t*3**c)
                l = setup(n+t)[3]
                z = 2**(S-s)
                Z = 3**(t-l+L)
                a = 1
                x = 3**t
                if z >= 3**c or Z >= 3**c:
                    continue
                A, B = a+2**s*3**L*z, x+2**S*3**l*Z
                if A >= Q or B >= Q*2**t:
                    continue
                check(B == 3**t*A and 3**t*z == 2**(S-s)*3**(l-L)*Z,
                      "synthetic carry scaling")
                propagated += 1
    print("index identities, simultaneous small hits, synthetic propagations:",
          total,hits,propagated)


if __name__ == "__main__":
    constants()
    rotations()
    cross_rows()
    two_rows()
    synthetic()
    centers()
    transfer()
