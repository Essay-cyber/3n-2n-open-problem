"""Checks for Waring_Adjacent_Resultants_20261230.md, Python 3.9+.
Only integer and rational arithmetic is used. The small curves exercise the
algebraic identities, not the large-b height hypotheses or the conjecture.
"""
from math import factorial, gcd, comb
from fractions import Fraction as Q
from random import Random

B0 = 20_000_000
al, ah = Q(".5849625007"), Q(".5849625008")
h = Q(".025")


def log_bounds(n):
    t = Q(n-1, n+1)
    val = sum(2*t**(2*i+1)/(2*i+1) for i in range(40))
    return val, val + 2*t**81/(81*(1-t*t))


def constants():
    l2, u2 = log_bounds(2)
    l3, u3 = log_bounds(3)
    assert al < l3/u2-1 < u3/l2-1 < ah
    assert 24*2561 < 2**16 and factorial(46) < 2**200
    assert 2560+23+16 == 2599
    for m, left, right in [(23, ".5751", ".5781"), (44, "1.1001", "1.1058"),
                           (46, "1.1501", "1.1560")]:
        for c, bound in ((16, left), (2599, right)):
            assert m*h + Q(c*m+200, B0) < Q(bound)
    assert 46*h + Q(46*2599+200+12*23, B0) < Q("1.1561") < 2*al
    assert Q(".5781") < al
    for a, b in (("1.1001", ".0698"), ("1.1058", ".064"),
                 ("1.1501", ".0198"), ("1.1560", ".0139")):
        assert 2*al > Q(a)+Q(b)
    assert Q("1.1001")-al < Q(".5152")
    assert Q("1.1501")-al < Q(".5652")
    assert h+ah+Q(2599+3+1,B0) < 1
    assert h+2*ah+Q(2599+6,B0) < 1+al
    assert 2560+2599 == 5159 and 2*2560+2599 == 7719
    assert 2560+2560+23+8 == 5151
    print("height table, ratios, derivative cost and prime-power bounds: OK")


def separation(mult, rows, cap, limit, upper):
    # Enclose j(1-alpha-delta)-k*mult*alpha. Opposite signs only
    # increase the absolute gap, and k>cap is covered by monotonicity.
    low = Q("-.0009")
    upper = Q(upper)
    lo = Q(limit)
    assert (cap+1)*mult*al-rows*(1-al-low) > lo
    gaps = []
    for j in range(1,rows+1):
        for k in range(cap+1):
            a = j*(1-ah-upper)-k*mult*ah
            b = j*(1-al-low)-k*mult*al
            gap = max(a,-b)
            assert gap > lo, (j,k,gap)
            gaps.append((gap,j,k))
    return sorted(gaps)


def windows():
    g = separation(2,23,9,".02588",".0006")
    assert [(j,k) for _,j,k in g[:2]] == [(17,6),(14,5)]
    assert 24*al-14-14*Q(".0009") > Q(".02649")
    assert 10*2*al-23*(1-al+Q(".0009")) > 1
    assert Q(".02588")*B0-114 > Q(".0258")*B0 > h*B0+7719
    separation(1,6,5,".07",".0009")
    g = separation(1,11,10,".01325",".0009")
    assert g[0][1:] == (7,5)
    assert 11*al-11*(1-al+Q(".0009")) > 1
    assert Q(".01325")*B0-53 > h*B0/2+5151
    assert Q(".07")*B0-28 > h*B0+5159
    print("gaps for reflection, low span and multiplicity: OK")


# Univariate integer polynomials, represented by lists from low to high.
def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def add(a,b,sign=1):
    c = a[:] + [0]*max(0,len(b)-len(a))
    for i,x in enumerate(b):
        c[i] += sign*x
    return trim(c)


def mul(a,b):
    if not a or not b:
        return []
    c = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return trim(c)


def det(rows):
    n = len(rows)
    work = {0:[1]}
    for row in rows:
        new = {}
        for mask, val in work.items():
            for j in range(n):
                if mask & (1<<j) or not row[j]:
                    continue
                sign = (-1)**bin(mask>>(j+1)).count("1")
                target = mask | (1<<j)
                new[target] = add(new.get(target,[]),mul(val,row[j]),sign)
        work = new
    return work.get((1<<n)-1,[])


def sylvester(f,g):
    r,l = len(f)-1,len(g)-1
    rows = []
    for poly, count in [(f,l),(g,r)]:
        for i in range(count):
            rows.append([[]]*i+poly[::-1]+[[]]*(count-1-i))
    return det(rows)


def radial(f):
    a = min(i+j for i,j in f)
    d = max(i+j for i,j in f)
    arr = [[0]*(k+1) for k in range(a,d+1)]
    for (i,j),v in f.items():
        arr[i+j-a][i] = v
    return a,arr


def point(f,s,t):
    value = dx = dy = 0
    for (i,j),v in f.items():
        v = v*s**i*t**j
        value += v
        dx += i*v/s
        dy += j*v/t
    return value,dx,dy


def check_pair(f,g,A,B,p,q):
    s,t = Q(A*p,B),Q(A*q,B)
    vf,fx,fy = point(f,s,t)
    vg,gx,gy = point(g,s,t)
    assert vf == vg == 0
    a,cf = radial(f)
    c,cg = radial(g)
    r,l = len(cf)-1,len(cg)-1
    assert r>=1 and l>=1
    n = l*a + r*c + r*l
    R = sylvester(cf,cg)
    if not R:
        return None
    assert len(R)<=n+1
    left = sylvester([[z[-1]] for z in cf],[[z[-1]] for z in cg])
    right = sylvester([[z[0]] for z in cf],[[z[0]] for z in cg])
    assert (left or [0])[0] == (R[-1] if len(R)==n+1 else 0)
    assert (right or [0])[0] == R[0]
    assert sum(v*p**i*q**(n-i) for i,v in enumerate(R)) == 0
    u = next(i for i,v in enumerate(R) if v)
    v = n+1-len(R)
    L,K = R[-1],R[u]
    assert L%q==0 and K%p==0
    assert min(abs(L),abs(K))*sum(map(abs,R)) >= p*q*gcd(L,K)
    derivative = sum(i*R[i]*p**(i-1)*q**(n-i) for i in range(1,len(R)))
    if derivative:
        assert fx*gy != fy*gx
    else:
        assert sum(map(abs,R)) >= max(p,q)**2
    return (u,v,L,K,bool(derivative))


def translated(f,q,U,A):
    # Directly compute C(w,y),D1(w,y) in (17).
    D = max(i+j for i,j in f)
    m = D-min(i+j for i,j in f)
    poly = {}
    for (i,j),coef in f.items():
        r = D-i-j
        for a in range(i+1):
            for b in range(r+1):
                key = (a+j+r-b,b)
                poly[key] = poly.get(key,0)+coef*comb(i,a)*comb(r,b)*(-1)**b
    poly = {k:v for k,v in poly.items() if v}
    assert poly and max(j for i,j in poly)<=m
    even = [1]
    odd = []
    C,D1 = {},{}
    for k in range(D+1):
        for j in range(m+1):
            coef = poly.get((k,j),0)
            C[j] = add(C.get(j,[]),[coef*x for x in even])
            D1[j] = add(D1.get(j,[]),[coef*x for x in odd])
        even,odd = mul([0,1],odd),add(even,odd,-1)
    assert any(C.values()) or any(D1.values())
    for x in (0,-1,q,-q-1,2):
        w = x*(x+1)
        val = sum(c*x**i*U**j*A**(m-j) for (i,j),c in poly.items())
        chk = sum((U**j*A**(m-j))*sum(c*w**k for k,c in enumerate(add(C[j],[x*t for t in D1[j]])))
                  for j in C)
        assert val==chk
        if x==q:
            assert val==0
        if x in (0,-1):
            assert val%(q-x)==0


def experiments():
    rng = Random(31523)
    cases = axis = simple = 0
    for b in range(6,26):
        A,B = 2**(b-1),3**b
        q = B//A+1
        q += (1-q%2)
        p,U = q+1,A*q-B
        assert p%2==0 and gcd(A,U)==1
        f = {(3,0):B*q,(1,1):-A*p*p}
        g = {(0,3):B*p,(1,1):-A*q*q}
        u,v,L,K,ok = check_pair(f,g,A,B,p,q)
        assert u==v==1 and ok and abs(L)*p**3==abs(K)*q**3
        assert check_pair(f,f,A,B,p,q) is None
        # Tangent pair without a common component, beyond the height bound.
        f0 = {(1,0):B,(0,0):-A*p}
        g0 = {(1,0):B,(0,0):-A*p+(A*q)**2,(0,1):-2*A*q*B,(0,2):B**2}
        assert not check_pair(f0,g0,A,B,p,q)[-1]
        for _ in range(10):
            def exact():
                poly = {}
                for k in range(7):
                    i = rng.randrange(3)
                    j = rng.randrange(3-i)
                    d = rng.randrange(2)
                    coef = rng.choice([-5,-3,-2,1,4])
                    for loc,x in [((i+d,j+1-d),B),((i,j),-A*(q+d))]:
                        poly[loc] = poly.get(loc,0)+coef*x
                return {k:x for k,x in poly.items() if x}
            f,g = exact(),exact()
            translated(f,q,U,A)
            v = check_pair(f,g,A,B,p,q)
            if v is not None:
                cases+=1
                axis += int(v[0]+v[1]>0)
                simple += int(v[-1])
    assert cases>=150 and axis and simple
    print("20 double-axis examples, 20 common components, 20 tangencies: OK")
    print("200 reflection tests, nonzero resultants =",cases,
          "axis removal =",axis,"simple roots =",simple)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    constants()
    windows()
    experiments()

