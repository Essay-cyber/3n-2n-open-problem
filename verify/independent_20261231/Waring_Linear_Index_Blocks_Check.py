"""Exact finite checks for Waring_Linear_Index_Blocks_20261229.md.
Run with Python 3.10+, with or without -O. No external packages.
"""
from math import gcd
from fractions import Fraction as F
from collections import Counter
from random import Random


def check(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def logs(q):
    z = (F(q)-1)/(q+1)
    low = 2*sum(z**(2*i+1)/(2*i+1) for i in range(48))
    return low, low+2*z**97/(97*(1-z*z))


def cert():
    a,A = logs(2)
    b,B = logs(3)
    u,U = 2*a-B, 2*A-b
    d,D = u-B/4, U-b/4
    mu = b-A
    check(d > F('0.013029') and D < F('0.01303'))
    check((u-2*D)/(B+D) > F('0.23534'))
    check(D/(mu+D) < F('0.03114'))
    check(d/(B+D) > F('0.0117') and d/(B+B/4) > F('0.00948'))
    check(4*(1+d)/d < 320)
    check(5*(1+d)/d < 395)
    check(F(7,100)*4096*d > 3*A+logs(F(5))[1])
    check(F(1,5)/D > 15 and 3**3*2**4 < 5**4)
    check(F(3,100)*b-F(107,100)*D > F('.018'))
    check(u-B/5 > F(3,100)*B)
    check(F('.018')*4096 > 16*A)
    check(d*4096 > 70*A and (b/4-d-D)*4096 > B)
    check((d-(B+D)/100)*4096 > 2*A)
    check((d-(B+B/4)/125)*4096 > 2*A)
    check(mu-A/20-B/3 > F('0.00460'))
    check(4096*F('0.00460') > 20*A)
    check(340*F(1,2**70) < F(1,6))
    check(F('1.23534')**2 > F(5,4))
    check(F(7,12)+3*F(1,2**34) < 1)
    check(F(5,2)*16/101 < F(1,2))
    check((3*B-5*a)*4096 < -50*a)
    check(F(101,6000)+F(1,2**20) < F(1,50))
    check(F(1,2) > F(42,200)*2)
    check(a-B/4-a/20-B/3 > F('.01763'))
    print("logarithmic, geometric and CRT margins passed")


def fs(count, m, a, b):
    """Sum of floor((a*i+b)/m) for 0 <= i < count, signed offsets."""
    ans = 0
    while count:
        u,a = divmod(a,m)
        v,b = divmod(b,m)
        ans += u*count*(count-1)//2+v*count
        count,b = divmod(a*count+b,m)
        if count:
            a,m = m,a
    return ans


def floor_columns(i, H):
    """The four sums in (3) for the numerator H and its own width H/Q^2."""
    s,Q = 3**(i//4), 1 << i
    def col(a,m):
        return fs(s-1,m,a,a)
    return (col(H*(Q+1),Q*Q), col(H,Q), col(H*(Q+1),3*Q*Q), col(H,3*Q))


def total(cols):
    a,b,c,d = cols
    return a-b-c+d


def trial_blocks():
    # Exact cross-checks at small exponents where s_i L_i < 1.
    # Use arbitrary odd starting numerators and targeted rational slopes.
    rng = Random(3611)
    stats = Counter()
    for N in (12,16,20):
        for _ in range(32):
            num = rng.randrange(2**N//16, 2**N//4) | 1
            k = N+rng.randrange(N//4+1)
            p = 1+6*rng.randrange(1,8)
            q = rng.choice((1,2,3,4,5,6,7,9))
            while gcd(p,q) > 1:
                p += 6
            # At k arrange p/q inside the window; round to an odd numerator.
            scale = (1 << k)
            t = rng.randrange(2,6)
            target = p + (3**k//(24*scale*q))*6
            while gcd(target,q) > 1:
                target += 6
            center = (target*scale*scale*t)//(q*(scale*t+1))
            H0 = (center//3**(k-N)) | 1
            for base in (num,H0):
                if base <= 0:
                    continue
                last = {}
                for i in range(N,N+N//4+1):
                    s,Q,H = 3**(i//4),1<<i,base*3**(i-N)
                    check(H % 2 == 1 and H*s < Q**2)
                    cols = floor_columns(i,H)
                    direct = [0,0,0,0]
                    slopes = Counter()
                    for h in range(1,s):
                        bot = h*H//Q
                        top = h*H*(Q+1)//(Q*Q)
                        for t,val in enumerate((top,bot,top//3,bot//3)):
                            direct[t] += val
                        if top > bot and top % 3:
                            slopes[F(top,h)] += 1
                    check(tuple(direct) == cols)
                    check(total(cols) == sum(slopes.values()))
                    stats["four-sum rows"] += 1
                    stats["rank >=2"] += len(slopes) >= 2
                    for z, count in slopes.items():
                        den = z.denominator
                        u = (s-1)//den
                        check(count == u-u//3)
                        if den*s*H < Q*Q:
                            check(len(slopes) == 1)
                        if den == 1:
                            stats["primitive"] += 1
                        line = z*F(2,3)**i
                        for other,(j,old) in last.items():
                            if other != line:
                                det = abs(3**(i-j)*old.numerator*den -
                                          2**(i-j)*z.numerator*old.denominator)
                                check(1 <= det < 3**(i-j)*old.denominator*den *
                                      F(base*3**(j-N),4**j))
                                stats["different slopes"] += 1
                        if line in last:
                            j,old = last[line]
                            step = i-j
                            check(old.denominator == den*3**step//gcd(den,2**step))
                            stats["same slope"] += 1
                        last[line] = (i,z)
    check(all(stats[key] for key in ("different slopes","same slope","primitive","rank >=2")))
    print("small blocks:",dict(stats))


def ray_weights():
    for q in range(1,2001):
        a = (q & -q).bit_length()-1
        value = sum(F(gcd(q,2**t),q*3**t) for t in range(a+1))
        value += F(2**a,2*q*3**a)
        check(value == (3-F(3,2)*F(2,3)**a)/q)
        if q >= 3:
            check(value <= F(7,12))
    print("ray masses: 2000")


def local_weights():
    # Double the nodes so every node is integral. The barycentric
    # ratios are unaffected by the common dilation.
    for D in list(range(1,25))+[40,80,150]:
        nodes = [1]+[101*(2*j-1) for j in range(1,D+1)]
        def weight_den(x):
            val = x
            for y in nodes:
                if x != y:
                    val *= abs(x*x-y*y)
            return val
        ref = weight_den(1)
        total_weight = F(0)
        for j,x in enumerate(nodes[1:],1):
            ratio = F(ref, weight_den(x))
            check(ratio <= F(4,101*(2*j-1)**2))
            total_weight += ratio
        check(total_weight < F(8,101))
    print("local interpolation weight tests: 27")

def integer_pair(j, q):
    Q,H = 2**j,3**j
    if q == 1:
        p = H//Q+1
        if p % 3 == 0:
            p += 1
    else:
        p = 1+6*((2*H-Q)//(6*Q)+1)
    check(q in (1,2) and gcd(p,3*q) == 1)
    # a < pQ/(q(Q+1)) means p/q lies strictly in the natural window.
    z = p*(Q//q)
    u,v = 2**(j//20), 3**(j//3)
    step = u*v
    offset = -H % u
    offset += u*((z-offset)*pow(u,-1,v)%v)
    lo = offset + step*((z-(Q+1)*offset)//((Q+1)*step))
    hi = lo+step
    check(0 < lo*(Q+1) < z < hi*(Q+1))
    for a in (lo,hi):
        w = z-a
        check(99*H < 100*w < 101*H and w != H)
        check(w%u == H%u and w%v == 0)
        check(9*w < 10*Q*a < 11*w)
    return z-lo,z-hi


def check_secondary(N, anchor, result):
    # N divisible by 4, hence E_N is rational. Raise to 100 for E_(1.07 N).
    E = F(3**(N + N//4), 4**N)
    c = F(anchor, 3**N)
    v = sum(F(3**(i+i//4),4**i) for i in range(N,N+4))*F(256,13)
    error = abs(result-F(3,2)-c*v/2)
    check(result > F(3,2)+5*E)
    check((error/400)**100 < E**107)
    print("secondary term / E_N and residual / E_N (display only):",
          float((result-F(3,2))/E), float(error/E))


def full_examples():
    N = 4096
    j = N+N//8
    left,right = j-j//100,j+j//125
    num,other = integer_pair(j,1)
    half,_ = integer_pair(j,2)
    mult = 3**(j-N)
    check(all(z%mult == 0 for z in (num,other,half)))
    nums = [z//mult for z in (num,other,half)]
    sums = [F(0)]*3
    indicators = [0]*3
    cols_count = same_cols = 0
    for i in range(N,5*N//4+1):
        s,Q,H = 3**(i//4),2**i,3**i
        phi = 2*s//3
        cols = []
        for r,Z in enumerate(nums):
            check(Z != H and (Z-H) % ((2**(j//20))*s) == 0)
            check(Z % 2 and 99*H < 100*Z < 101*H)
            y = Z//Q+1
            hit = ((Q*y-Z)*Q < Z and y%3 != 0)
            indicators[r] += int(hit)
            row = floor_columns(i,Z)
            cols.append(row)
            cols_count += 1
            m = total(row)
            check(m == phi if hit else 2*m <= phi)
            sums[r] += F(m,phi)
        if left <= i <= right:
            if i != j:
                check(cols[0] == cols[1])
                same_cols += 1
            else:
                check(cols[0][1::2] == cols[1][1::2])
            if i < j:
                for r in range(3):
                    check(total(cols[r])*3**(j-i) == phi)
                check(2*3**(j-i)*s*max(nums) < Q*Q)
            elif i == j:
                check([total(c) for c in cols] == [phi,0,phi//2])
            else:
                check(all(total(c) == 0 for c in cols))
                check(2*4**(i-j)*s*max(nums) < Q*Q)
        nums = [z*3 for z in nums]
        if (i-N) % 256 == 0:
            print("large block through", i, flush=True)
    check(indicators == [1,0,0])
    check(abs(sums[0]-F(3,2)) < F(1,2**60))
    check_secondary(N,num//mult,sums[0])
    check(abs(sums[2]-1) < F(1,2**60))
    print("large synthetic block: rows and identical noncentral four-sum tuples:",
          cols_count, same_cols)
    print("primitive counts:", indicators, "normalized sums (display only):",
          [float(z) for z in sums])


if __name__ == '__main__':
    cert()
    trial_blocks()
    ray_weights()
    local_weights()
    full_examples()
    print("all checks passed")
