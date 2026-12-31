"""Exact checks for Waring_Cubic_Lifting_20261230.md. Python 3.9+.
Run without -O. Toy polynomials test algebra, not the large-b hypotheses.
"""
from fractions import Fraction as Q
from math import gcd
from random import Random

lo, hi = Q(".5849625007"), Q(".5849625008")
h = Q(".025")


def logs(n):
    t = Q(n-1,n+1)
    a = sum(2*t**(2*i+1)/(2*i+1) for i in range(40))
    return a,a+2*t**81/(81*(1-t*t))


def number(r):
    return (r+7)*2560+5*r+1


def margins():
    a,b = logs(2)
    c,d = logs(3)
    assert lo<c/b-1<d/a-1<hi
    for alpha in (lo,hi):
        for delta in (-Q(".0009"),0,Q(".0009")):
            s = 12*alpha-7+7*delta
            g = 7*alpha-4+4*delta
            assert s>Q(".01325") and g>Q(".09113")
            assert g-s>Q(".07248") and g+s>Q(".10438")
            if delta<=0:
                assert g-s>Q(".075187")
            assert g-2*s>Q(".0466")
            assert alpha-13*s>Q(".24")
            assert 1-delta>s
    assert number(20)==69221 and number(23)==76916
    for b,cost in [(20_000_000,0),(8_000_000_000,32)]:
        K=h*b+5159
        rate=(number(23)-1)*cost
        assert K+3*Q(".0219")*b+rate<Q(".09113")*b
        assert K+2*Q(".0219")*b+rate+13<Q(".07248")*b
        assert 4*K+rate+20<Q(".1015")*b
        assert K+31*2<Q(".0466")*b
        assert Q(".24")*b>13*31
    for b,cost in [(100_000_000,0),(8_000_000_000,16)]:
        assert 3*(h*b+5159)+13+(number(20)-1)*cost<Q(".075187")*b
    assert Q(".10438")-Q(".1015")>Q(".0028")
    assert Q(".1015")-Q(".09113")<Q(".0104")
    assert 7*Q(".0104")<Q(".99")
    cnt=0
    for r in range(1,24):
        cap=max(6,r)
        for M in range(7):
            J=[max(j for j in range(cap+1) if (M+5*j-m)%7==0) for m in range(8)]
            for u,v in zip(J,J[1:]):
                assert v-u in (-4,3)
                if u>=21:
                    assert v-u==-4
                cnt+=1
    print("logarithms, growth budgets, determinant degrees, transitions:",cnt,"OK")


def trim(f):
    return {k:v for k,v in f.items() if v}


def add(f,g,k=1):
    s=f.copy()
    for ij,v in g.items():
        s[ij]=s.get(ij,0)+k*v
    return trim(s)


def product(f,g):
    out={}
    for (i,j),u in f.items():
        for (k,l),v in g.items():
            pair=(i+k,j+l)
            out[pair]=out.get(pair,0)+u*v
    return trim(out)


def norm(f):
    return sum(map(abs,f.values()))


def shift(f):
    M=max(7*i-5*j for i,j in f)
    return M,{(M-7*i+5*j,j):u for (i,j),u in f.items()}


def fdata(f):
    i,fv=shift(f)
    a,l=fv[0,0],-fv[0,7]
    assert i%7==0 and a>l>0
    m0=gcd(a,l)
    return fv,a,l,m0,m0*max(Q(1),Q(norm(fv)-a-l,a-l))


def divide(f,g):
    fv,a,l,m0,growth=fdata(f)
    M,H=shift(g)
    r=max(j for i,j in H)
    # Injected test monomials can lie 7*(20+5)+5*23 = 290 layers down.
    for m in range(1+7*25+5*23):
        if not H:
            return None
        assert all(i>=m and j<=r and (M+5*j-i)%7==0 for i,j in H)
        J=max(j for j in range(max(r,6)+1) if (M+5*j-m)%7==0)
        s=J//7
        L={j:v for (i,j),v in H.items() if i==m}
        u,w=a//m0,l//m0
        rem=sum(L.get(J-7*k,0)*w**k*u**(s-k) for k in range(s+1))
        if rem:
            return m,J,rem
        C={}
        while L:
            j=max(L)
            assert j>=7 and L[j]%w==0
            coef=-L.pop(j)//w
            C[m,j-7]=coef
            L[j-7]=L.get(j-7,0)-u*coef
            if not L[j-7]:
                del L[j-7]
        nxt=add({ij:m0*v for ij,v in H.items()},product(C,fv),-1)
        assert norm(nxt)<=growth*norm(H)
        H=nxt
    raise AssertionError("toy division did not terminate")


def layer_examples():
    rng=Random(712)
    for i in range(180):
        # F has weight-zero part m0*(a0-l0*h^7).
        m0=1+i%3
        f={(0,0):m0*rng.randrange(4,10),(5,7):-2*m0,
           (2,3):rng.randrange(-3,4),(4,6):rng.randrange(-2,3)}
        f=trim(f)
        q=trim({(rng.randrange(6),rng.randrange(17)):rng.choice([-2,1,3])
                for _ in range(10)})
        g=product(f,q)
        assert divide(f,g) is None
        # Preserve initial success and prescribe a later failure by adding
        # a monomial of strictly smaller weight than every term of g.
        gg=product(g,{(20,0):1})
        bad=add(gg,{(0,i%24):1})
        fail=divide(f,bad)
        assert fail[0]==shift(gg)[0]+5*(i%24) and fail[2]!=0
    print("180 exact multiples, 180 prescribed obstruction layers: OK")


def det(A):
    n=len(A)
    work={(0):Q(1)}
    for row in A:
        nw={}
        for mask,v in work.items():
            for i,u in enumerate(row):
                bit=1<<i
                if not u or bit & mask:
                    continue
                key=mask|bit
                nw[key]=nw.get(key,0)+(-1)**bin(mask>>(i+1)).count("1")*v*u
        work=nw
    return work.get((1<<n)-1,0)


def result_at(f,g,x):
    def coeff(poly):
        arr=[0]*(1+max(j for i,j in poly))
        for (i,j),v in poly.items():
            arr[j]+=v*x**i
        return arr[::-1]
    F,G=coeff(f),coeff(g)
    mat=[]
    for v,n in ((F,len(G)-1),(G,len(F)-1)):
        for k in range(n):
            mat.append([0]*k+v+[0]*(n-1-k))
    return det(mat)


def res_examples():
    rng=Random(205)
    for _ in range(25):
        f={(5,7):-1,(0,0):7,(2,3):1,(4,6):2}
        g=trim({(rng.randrange(5),rng.randrange(1,7)):rng.choice((-2,-1,1,3))
                for _ in range(6)})
        r=max(j for i,j in g)
        mf,F=shift(f)
        mg,G=shift(g)
        v=Q(rng.randrange(2,8))
        power=r*mf+7*mg+35*r
        assert result_at(F,G,v)==v**power*result_at(f,g,v**-7)
    # Norm of a constant v^m on a rank-seven algebra contributes v^(7m).
    for m in range(1,8):
        for v in (2,3,5):
            F={(0,7):1,(0,0):-4,(1,3):1}
            G=add(product(F,{(1,1):1}),{(m,0):1})
            assert abs(result_at(F,G,v))==v**(7*m)
    print("25 Sylvester substitutions and 21 rank-seven norm tests: OK")


def cubic_examples():
    # Exact synthetic coordinates v=1/N,h=H, q=N^7,y=H/N^5.
    # They are NOT Waring data. Fhat=a-h^7+v*c*h^3 vanishes here.
    # A multiple of F has zero residue. Adding 1-x^12*y^17 preserves
    # the exact zero and gives a unit obstruction. Vary all three rows.
    count=0
    for H in (5,7,11,19):
        N=H**17
        q=N**7
        A=N**5
        B=A*q-H
        a,l,c=H**7-1,1,H**14
        f={(0,0):a,(5,7):-l,(2,3):c}
        base=product(f,{(10,14):1})
        for shiftj in (0,1,2):
            for obstruction in (0,1,-1,2,-2):
                g=product(add(base,{(0,0):1,(12,17):-1},obstruction),{(0,shiftj):1})
                assert all(sum(v*q**i*Q(H,A)**j for (i,j),v in poly.items())==0
                           for poly in (f,g))
                Mf,F=shift(f)
                Mg,G=shift(g)
                J=21+shiftj
                R=sum(G.get((0,J-7*k),0)*a**(3-k)*l**k for k in range(4))
                D=c*G.get((0,J-7),0)-a*G.get((1,J-4),0)
                assert R==obstruction and D==a*obstruction
                num=A*a**10*l**4*D**7
                assert (2*R-1)**7*B<128*num<(2*R+1)**7*B
                assert (R==0)==(128*abs(num)<B)
                if R:
                    assert B*R**7!=num
                count+=1
    print(count,"synthetic cubic tests in rows 21, 22, 23: OK")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    margins()
    layer_examples()
    res_examples()
    cubic_examples()

