"""Rational checks for Waring_20_Blocks_20261226.md. Python >=3.9.

No third-party packages. The cutoffs, all subsets of cuts, all archimedean
comparisons, and the small certificate checks use integers or Fractions.
Decimal displays alone are rounded. This is not a verification of algebraic
geometry or a recomputation of the large stored bit slices.
"""
from fractions import Fraction as F
from itertools import combinations
from math import ceil, factorial as fact, prod, gcd

N0 = 3_200_000_000
DATA = [
    (4, "0", [6,7,7], "4.032 5.086 5.086", "1 0.75 0.94 0.94", "0.839677",
     "0.0621 0.1585 0.22655 0.2271", 230, "1.242"),
    (4, "0.01", [6,6,6], "4.28 4.28 4.28", "1 1 1 1", "0.84045",
     "0.078 0.175 0.251 0.257", 285, "1.53"),
    (3, "0.03", [8,8], "8.129 8.129", "1 1 1", "0.79315",
     "0.042 0.095 0.102", 285, "1.53"),
    (3, "0.04", [7,7], "6.693 6.693", "1 1 1", "0.79315",
     "0.051 0.116 0.13", 285, "1.53"),
    (3, "0.05", [6,6], "5.403 5.403", "1 1 1", "0.79315",
     "0.063 0.143 0.155", 285, "1.53"),
    (3, "0.06", [5,5], "4.276 4.276", "1 1 1", "0.79315",
     "0.079 0.176 0.18", 285, "1.53"),
    (3, "0.08", [4,4], "3.446 3.446", "1 1 1", "0.79315",
     "0.098 0.218 0.222", 285, "1.53"),
    (3, "0.11", [3,3], "2.746 2.746", "1 1 1", "0.79315",
     "0.133 0.275 0.2765", 285, "1.53"),
    (2, "0.15", [5], "6.428", "1 1", "0.7064",
     "0.052 0.055", 285, "1.53"),
    (2, "0.16", [4], "4.586", "1 1", "0.7064",
     "0.0728 0.073", 285, "1.53"),
    (2, "0.178", [3], "3.282", "1 1", "0.7064",
     "0.102 0.1026", 285, "1.53"),
]


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def logs(x, terms=40):
    # ln(x) from the atanh series, with a geometric bound for the tail.
    z = (F(x)-1)/(F(x)+1)
    check(0 <= z < 1, "input range")
    low = 2*sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    return low, low + 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))


def elementary():
    l2, h2 = logs(2)
    l3, h3 = logs(3)
    check(l2/h3 > F(".630929") and h2/l3 < F(".631"), "beta")
    check(logs(F(7501,7500))[1]/l3 < F(".00013"), "mu")
    check(l3 > F("1.098") and h2 < F(".694"), "natural logs")
    check(N0*(F("1.261728")-F("1.2616"))*l3 > h2, "separation")
    check(1-l2/(5*h3) < F(".874"), "Habsieger input")
    check(24*F(".000101")+2*F(".021") < F(".045"), "resultant")
    check(F(4)*F(".0023") < F(".0094"), "square auxiliary")
    check(F(".63079")*10-6 > F(".026"), "square margin")
    check(F(".012")*24 < F(".63079"), "square coefficient dominance")
    for ell in range(3, 25):
        m = ceil(F(".721")*ell-F(".002"))
        t = ceil(F(".630")*ell-F(".002"))
        check(F(".63079")*(ell-F(".001"))-F(".001")
              >= F(".874")*(F(".721")*ell-F(".002")), "real order")
        check(F(".6309")*(ell-F(".001"))-F(".001")
              >= F("1.000001")*(F(".630")*ell-F(".002")), "2-order")
        d = ceil(F(sum(x+ceil(F(x,2)) for x in (ell,m,t))-3,3))
        check(8*d >= 9*ell, "Wronskian")
        check(F(300*ell, 23*d-24*ell) <= 160, "quadratic dimensions")
    for d in range(2,25):
        i = ceil((F(".63079")*(d-F(".001"))-F(".001"))/F(".874"))
        j = ceil((F(".6309")*(d-F(".001"))-F(".001"))/F("1.000001"))
        check(d+i+j > 2*d+1, ("linear map ramification", d))
    check(175000+30 < F(".0001")*N0*l3, "pair height")


def volume(z, edges):
    # Factorial times the volume suffices for the ratio.
    p = len(edges)
    return sum((-1)**j*max(F(0),z-sum(e))**p
               for j in range(p+1) for e in combinations(edges,j))


def certify(row):
    p, u, steps, gaps, edges, b, cuts, C, D = row
    u, b, D = map(F, (u,b,D))
    g, c, t = ([F(z) for z in s.split()] for s in (gaps,edges,cuts))
    check(len(g)==len(steps)==p-1 and len(c)==len(t)==p, "row sizes")
    check(g == sorted(g) and min(g)>1 and min(c)>0 and max(c)==1, "ordering")
    check(0<t[0] and all(x<y for x,y in zip(t,t[1:])) and t[-1]<b<1, "cuts")
    check(all((F("1.2616")*(1+u))**j > x for j,x in zip(steps,g)), "spacing")
    check(sum(c[i]/prod(g[:i]) for i in range(p)) < D, "degree budget")
    w = volume(b,c)
    diff = volume(1,c)-2*w
    check(diff>0, "volume")
    cost = F(".694")*D*w/diff
    check(cost < C-4, "pigeonhole")
    check(D*F(".694") < 3, "norm overhead")
    margin = F("1.261728")*(1+u)*(b-t[-1])+t[-1]-1
    check(margin > F(".0000055") and margin*N0*F("1.098")>C, "vanishing")
    t = [F(0)] + t
    bounds, extra, heights, pairs, degrees = [], [], [], [], []
    for s in range(1,p+1):
        B = prod(t[s]-x for x in t[:s])
        Bstar = B/prod(1-x for x in t[:s])
        H = fact(p)*(p*p*D+s*C)
        for nc in range(1,s+1):
            check(nc*min(g)**(s-nc) >= s, "constant coordinate factor")
        const_weight = F(s) if s < p else sum(c)/prod(c)
        ratio = B*const_weight*fact(p-s+1)*N0*F("1.098")/H
        check(ratio>1, ("constant coordinates",u,s))
        heights.append(ratio)
        if s == p:
            continue
        if u == 0 and s == 3:
            G0 = prod(g)
            check(F("15.0372") < 6*prod(c[1:])/(G0*B) < F("15.0374"),
                  "ordinary multidegree comparison")
            check(F("3.7817") < 1/(G0*B) < F("3.7819"), "unscaled derivative comparison")
            check(1/(G0*Bstar) < F("2.985"), "powered derivative comparison")
        for I in combinations(range(p-1),s):
            G = prod(g[i] for i in I)
            U = (c[I[0]+1]/(B*G) if s == 1 else 1/(Bstar*G))
            check(U<3, ("projection",u,s,I))
            bounds.append(U)
            if s < p-1:
                margin_extra = 1/(Bstar*G*min(g))
                check(margin_extra<1, ("extra cut",u,s,I))
                extra.append(margin_extra)
            for i in I:
                Grest = G/g[i]
                degree = 1/(Bstar*Grest)
                check(degree<24, ("degree and ratio",u,s,I))
                degrees.append(degree)
                pair = H/(B*fact(p-s+1)*Grest)
                check(pair<175000, ("mixed height",u,s,I))
                pairs.append(pair)
    print(f"{float(u):.3f} {sum(steps):2}   {float(cost):8.3f}   {float(margin):.9f}"
          f"   {float(min(heights)):9.3f}   {float(max(bounds)):.6f}"
          f"   {float(max(extra,default=0)):.6f}   {float(max(degrees)):6.3f}"
          f"    {float(max(pairs)):9.2f}")
    return sum(steps)


def farey():
    for m in range(4,130,2):
        seq = sorted({F(a,b) for b in range(1,m) for a in range(b+1)})
        widths = []
        marked = []
        for x,y in zip(seq,seq[1:]):
            b, d = x.denominator,y.denominator
            check((y-x)*b*d == 1 and b+d>=m, "Farey adjacency")
            if b+d==m:
                marked.append(x.numerator+y.numerator)
            else:
                widths.append(F(b+d-m,b*d))
        check(marked == [a for a in range(1,m) if gcd(a,m)==1], "mediants")
        check(min(widths)==F(4,m*(m+2)), "first additional gap")
    print("Farey thresholds checked for 64 even moduli.")


# Input from verify/independent_block_20261223/block_log.csv at the revision
# linked in the paper. Blob 41c1624de6443a1ceb0a4a2dd198139cda35f836.
# Timings omitted. These records are trusted for larger exponents.
RECORDS = """4096 5120 4020 047c516ce6c0c0af
5121 6401 5025 840bc8b6a932fcd8
6402 8002 6282 bb652c1916924e78
8003 10003 7852 d803ad2e3569676a
10004 12505 9817 b06668f669560470
12506 15632 12271 605e2f228a9db3a5
15633 19541 15340 dcbc89f3a9c1563e
19542 24427 19175 068a5f44f94d8d6f
24428 30535 23970 f2aee9a3d72d0068
30536 38170 29964 0f4d4c916826f8b8
38171 47713 37455 5c94b7c3917708cf
47714 59642 46819 4c55dd6cf7277806
59643 74553 58524 2c6cbd05720970a2
74554 93192 73156 efb8cca90c6155ee
93193 116491 91446 dff8a8f958527602
116492 145615 114308 05e72c83be2910eb
145616 182020 142886 a53bd52fbb7bab56
182021 227526 178608 d2396ca8e9274aee
227527 284408 223260 3a4445dbf7c65bb0
284409 355511 279076 8c72f0a918ca8e58
355512 444390 348847 57c2775b3a240e6c
444391 555488 436058 719de2a47b689783
555489 694361 545074 35a7645aa618002f
694362 867952 681342 35a2da22aec148c9
867953 1084941 851679 20568873d776ccdb
1084942 1356177 1064599 337890105db38d85
1356178 1695222 1330749 507d08bc96c8189c
1695223 2119028 1663437 8989f96290c58946
2119029 2648786 2079297 90ddac1d1fec4c9a
2648787 3310983 2599122 2b97318e6a1ecedd
3310984 4138730 3248904 24f9682ae4fcf178
4138731 5173413 4061129 3daacffa6fe5468e
5173414 6466767 5076412 8e94597bf64d19e3
6466768 8083460 6345517 0a5ab0fa45ee8b30
8083461 10104326 7931896 afbaa4c02a6229c5
10104327 12630408 9914870 175ac85f020a543b
12630409 15788011 12393589 3308129e61d2e10c
15788012 19735015 15491987 3f7d12d8e75986c3
19735016 24668770 19364985 fefe5af825ac2a36
24668771 30835963 24206231 76b8ac242d59e473
30835964 38544955 30257790 a09ee7c4dadd4aff
38544956 48181195 37822239 43442a02195d6416
48181196 60226495 47277799 fc898e2c950829aa
60226496 75283120 59097250 2f64626e64211e93
75283121 94103901 73871563 1f7dfffa50dbce52
94103902 117629877 92339454 8dd0b52221c07b5f
117629878 147037347 115424317 b7e639a7d8796186
147037348 183796685 144280398 6113ba9bf3aa172d
183796686 229745857 180350498 a58d33920a96e67d
229745858 287182322 225438123 742fe5007a2dc754
287182323 358977903 281797654 88539b07d2b1b7b1
358977904 448722380 352247069 648225de36ecdf05
448722381 560902976 440308836 3c451ffd07198656
560902977 701128721 550386046 4076f38465dc34e5
701128722 876410902 687982558 9dd9f12acb2b6dda
876410903 1095513628 859978198 45dd19c8fc57accd
1095513629 1369392036 1074972749 fa6b8ab33f4f96fe
1369392037 1711740046 1343715936 79d911b2da055a74
1711740047 2139675058 1679644920 c8f70070fbcb8453
2139675059 2674593823 2099556151 e89d0e824cfdc67e
2674593824 3343242280 2624445190 69e50be6a4c0e62c"""


def blocks():
    for n in range(2,4096):
        q = 1<<n
        a = 3**n
        check((a-1)//(q-1) == a//q, "prefix")
    check(3**200 < 2**317, "log_2(3)")
    check(151**100 < 2*150**100, "finite comparison")
    prev = 4095
    count = replayed = 0
    for row in RECORDS.splitlines():
        ns, es, hs, word = row.split()
        n,e,h = map(int, (ns,es,hs))
        value = int(word,16)
        check(n==prev+1 and n<=e and 4*e<=5*n, "coverage")
        check(h==(317*e+199)//200-n and h<n-64, "bit height")
        check(0<=value<2**64-1, "upper edge")
        if e >= 8003:
            check(n>=8003 and value and 7*n>64*800, "two-sided edge")
        if e <= 1_000_000:
            check((pow(3,e,1<<n) >> (n-64)) == value, "recomputed word")
            replayed += 1
        prev = e
        count += 1
    check(prev>=N0 and count==61, "last block")
    print("Certificate coverage:",count,"blocks through",prev,
          "independently recomputed:", replayed)
    print("The remaining recorded slices were not recomputed.")


if __name__ == "__main__":
    elementary()
    print("u   count     cost      margin         const         U       extra      deg      height")
    check([certify(row) for row in DATA]==[20,18,16,14,12,10,8,6,5,4,3], "bounds")
    farey()
    blocks()
    print("All arithmetic checks passed.")

