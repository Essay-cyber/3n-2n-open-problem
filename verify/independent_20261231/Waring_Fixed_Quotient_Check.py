"""Integer checks for Waring_Fixed_Quotient_20261229.md. Python 3.10+, no packages.
These are checks of the proofs, not a search at the large-index frontier.
"""
from math import gcd, isqrt
from random import Random


def check(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def ceildiv(a, b):
    return -(-a//b)


def ceiling_log3(num, den=1):
    a, b = -1, 1
    while 3**b * den < num:
        b *= 2
    while b-a > 1:
        c = (a+b)//2
        if 3**c * den >= num:
            b = c
        else:
            a = c
    return b


def best(z, r, B):
    """Last ordinary convergent to z/r with denominator at most B."""
    a,b = z,r
    p0,p1,q0,q1 = 0,1,1,0
    while b:
        t,s = divmod(a,b)
        p,q = t*p1+p0,t*q1+q0
        if q>B:
            break
        p0,p1,q0,q1 = p1,p,q1,q
        a,b = b,s
    e = z*q1-r*p1
    check(gcd(p1,q1)==1 and 1<=q1<=B and abs(e)*(B+1)<=r)
    return p1,q1,e


def brute(z,r,B):
    def item(t):
        g = (2*z*t+r)//(2*r)
        e = z*t-r*g
        return abs(e),t,g,e
    _,q,p,e = min(item(t) for t in range(1,B+1))
    return p,q,e


def inverse_test(S,Y,B,R,E):
    """Return whether S/Y wins the smallest-denominator tie-breaking rule."""
    check(gcd(S,Y)==1 and E and B>=2*Y)
    sgn = 1 if E>0 else -1
    t = B-(B+sgn*pow(S,-1,Y))%Y
    check(B-Y<t<=B and (S*t+sgn)%Y==0)
    return R>=(t+Y)*abs(E)


def directions(Q,R,B):
    return best(Q,R,B),best(Q-1,R,B)


def gate(rows):
    (g,h,e),(f,k,d) = rows
    return g==f and h==k and e>0>d


def three(rows,S,Q,H):
    g,h,_ = rows[0]
    a,b,_ = rows[1]
    for u,v in ((g,h),(a,b),(g+a,h+b)):
        d = gcd(u,v)
        if u//d == S and (Q-1)*(v//d)<H<Q*(v//d):
            return True
    return False


def one(rows,S,Q,H):
    g,h,_ = rows[0]
    a,b,_ = rows[1]
    if g%3==0:
        u,v = g,h
    elif a%3==0:
        u,v = a,b
    else:
        u,v = g+a,h+b
    d = gcd(u,v)
    return u//d==S and (Q-1)*(v//d)<H<Q*(v//d)


def verify_critical(rows,S,Y):
    g,h,_ = rows[0]
    a,b,_ = rows[1]
    i,j = g*Y-h*S,b*S-a*Y
    check(i>=0 and j>=0 and i+j<=2 and 0<=g*b-a*h<=11)
    check((i==0)==(g%3==0) and (j==0)==(a%3==0))
    if i and j:
        check(i==j==1)
        check((g+a)*Y==(h+b)*S and g*b-a*h==gcd(g+a,h+b))
    return (i,j)


def check_local(rows,S,T,q):
    g,h,_ = rows[0]
    return gate(rows) and (g%q)*(T%q)%q == (h%q)*(S%q)%q


def small():
    rng = Random(1229)
    count = 0
    for _ in range(3000):
        z = rng.randint(1,5000)
        r = 3**rng.randint(1,10)
        B = rng.randint(1,300)
        check(best(z,r,B)==brute(z,r,B),z,r,B)
        count += 1
    # General rational tests: include exact ties, both signs, and non-powers.
    transitions = ties = 0
    for y in range(2,18):
        for s in range(1,2*y+1):
            if gcd(s,y)>1:
                continue
            for b in (2*y, 3*y+1):
                for e in range(1-y,y):
                    if not e:
                        continue
                    sg = 1 if e>0 else -1
                    t = b-(b+sg*pow(s,-1,y))%y
                    threshold = (t+y)*abs(e)
                    for delta in (-y,0,y):
                        r = threshold+delta
                        if r<=y*abs(e) or (s*r+e)%y:
                            continue
                        z = (s*r+e)//y
                        # With an even modulus, numerator ties can only affect
                        # the first denominator, never the winning y >= 2 here.
                        winner = brute(z,r,b)[:2] == (s,y)
                        check(winner==inverse_test(s,y,b,r,e),s,y,b,e,r)
                        transitions += 1
                        ties += int(delta==0)
    check(ties>100)
    print("convergent/brute:",count,"critical tests:",transitions,"ties:",ties)


def test_instance(n,Q,synthetic=False):
    H = 3**n
    Y = ceildiv(H,Q)
    A = Q*Y-H
    check(Q>1 and 0<A<Q)
    B = 2*3**ceiling_log3(H,Q)
    p0 = ceiling_log3((B+1)*H,2*Q)
    check(2*Y<=B and B*Q<6*H)
    check(1<=p0<n)
    primitive = A<Y and Y%3!=0
    check((A<Y)==((H-1)//(Q-1)>H//Q))
    events = 0
    previous = None
    for p in range(p0-1, n+1):
        R,S = 3**p,3**(n-p)
        rows = directions(Q,R,B)
        for j,(g,h,e) in enumerate(rows):
            check(R*(g*Y-h*S)==h*(A-j*Y)-e*Y)
            if previous is not None:
                oldg,oldh,olde = previous[j]
                check(abs(e)>=abs(olde))
                if oldg%3==0:
                    check((3*g,h,e)==(oldg,oldh,olde))
            if primitive and p==p0:
                check(((g,h)==(S,Y))==inverse_test(S,Y,B,R,A-j*Y))
            if p>=p0+1 and g*Y!=h*S:
                check(13*H*(A-j*Y)>R*Q)
        previous = rows
        locked = all((g,h)==(S,Y) for g,h,_ in rows)
        if p==p0:
            check(three(rows,S,Q,H)==primitive)
            check(one(rows,S,Q,H)==primitive)
            if primitive:
                verify_critical(rows,S,Y)
        if primitive and p<=p0:
            (g,h,_),(a,b,_) = rows
            i,j = g*Y-h*S,b*S-a*Y
            check(i>=0 and j>=0 and i+j<3**(p0-p+1))
            if i and j:
                check((j*g+i*a)*Y==(j*h+i*b)*S)
        if primitive:
            if p<p0:
                check(not locked)
            if p>p0:
                check(locked)
        if p>=p0+1:
            g,h,_ = rows[0]
            check((gate(rows) and g==S and h%3!=0)==primitive)
            check((gate(rows) and S%g==0)==(A<Y))
            if gate(rows):
                check(0<g and g*(2*H//Q)<Q and h*S<Q)
            events += 1
    if synthetic:
        check(primitive)
    return events


def primes_to(top):
    arr = bytearray([1])*(top+1)
    for p in range(2,isqrt(top)+1):
        if arr[p]:
            for t in range(p*p,top+1,p):
                arr[t]=0
    return [p for p in range(2,top+1) if arr[p]]


def prime_tests():
    n=128
    H=3**n
    y=H//(1<<n)+1
    y+=int(y%3==0)
    Q=ceildiv(H,y)
    B=2*3**ceiling_log3(H,Q)
    p=ceiling_log3((B+1)*H,2*Q)+1
    S=3**(n-p)
    rows=directions(Q,3**p,B)
    check(gate(rows) and rows[0][:2]==(S,y))
    primes=[q for q in primes_to(8*n*n) if q>=n*n]
    # All the wrong T below have at least one deliberately planted prime.
    wrong=(y+primes[0],y-primes[1],y+primes[2]*primes[3])
    for t in (y,)+wrong:
        hits=sum(check_local(rows,S,t,q) for q in primes)
        check(hits==(len(primes) if t==y else (2 if t==wrong[-1] else 1)))
    print("local tests:",len(primes),"primes, one true and three planted cases")


def critical_families():
    # Sweep admissible abstract data. R and S are powers of 3, Q varies.
    from collections import Counter
    hist = Counter()
    for n in range(13,27):
        H = 3**n
        for y in range(4,600):
            if y%3==0 or 12*y*y>=H:
                continue
            Q = ceildiv(H,y)
            B = 2*3**ceiling_log3(H,Q)
            p = ceiling_log3((B+1)*H,2*Q)
            S = 3**(n-p)
            rows = directions(Q,3**p,B)
            check(three(rows,S,Q,H))
            check(one(rows,S,Q,H))
            hist[verify_critical(rows,S,y)] += 1
    print("critical synthetic pairs",sum(hist.values()),sorted(hist.items()))
    check(hist[1,1]>0)


def main():
    small()
    critical_families()
    count = 0
    for n in range(32,193):
        count += test_instance(n,1<<n)
    print("pure-power rows beyond the critical level:",count)
    num = levels = 0
    for n in (40,60,85,110,160,200,240,320,512):
        H=3**n
        for step in range(1,15):
            y=H//(1<<n)+step
            if y%3==0:
                continue
            Q=ceildiv(H,y)
            levels += test_instance(n,Q,True)
            num += 1
    print("synthetic failures (Q allowed to vary):",num,"levels:",levels)
    # At S=1 the extra 3-adic unit test cannot be omitted.
    for n in (60,110,160):
        H = 3**n
        y = H//(1<<n)+1
        y += (-y)%3
        if H%y == 0:
            y += 3
        Q = ceildiv(H,y)
        check(0 < Q*y-H < y and y%3==0)
        test_instance(n,Q)
        rr = directions(Q,H,2*3**ceiling_log3(H,Q))
        check(gate(rr) and rr[0][:2]==(1,y))
    print("3 nonprimitive endpoint cases passed")
    prime_tests()
    # R/X^2 = (4/3)^n / 3^floor(n/4); lower bound using the fourth power.
    check(4**4>3**5 and (4**4)**512 > 12**4*(3**5)**512)
    print("all checks passed")


if __name__=="__main__":
    main()
