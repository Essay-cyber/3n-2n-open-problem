"""Exact Bernstein certificate, endpoint bounds and independent checks."""
from height import *
def bern(z,w,c):
    h=4*c+(w-z)/2;s=(z+w)/40
    a={}
    def inc(k,j,c):
        for r in range(k+1):
            key=(r+j,k-r+j)
            a[key]=a.get(key,0)+c*comb(k,r)*9**(k+2*j)
    for i,t in enumerate([h,s,-1]):
        for j,u in enumerate([h,s,-1]):inc(i+j,0,c*t*u)
    for i,t in enumerate([2*h+s*s,-2*s,2]):
        for j,u in enumerate([c*c,-2*c,1]):inc(i,j,-t*u)
    return [sum(v*F(comb(i,k)*comb(j,l),comb(4,k)*comb(4,l)) for (k,l),v in a.items())
        for i,j in product(range(5),repeat=2)]
def adjust(x):return [x[0],2*x[1]-(x[0]+x[2])/2,x[2]]
def tp(c,fam):
    A=[[bern(F(23*i,2),F(j,10),c) for j in range(3)] for i in range(3)]
    v0=[]
    for k in range(25):
        rows=[adjust([A[i][j][k] for j in range(3)]) for i in range(3)]
        for j in range(3):v0+=adjust([row[j] for row in rows])
    check(min(v0)>40000)
    print('Bernstein coefficients, min',len(v0),min(v0))
    check(all(not (4729*m<=10000*b<=4732*m) for m in range(1,74) for b in range(m+1)))
    check(F(2*42*900,9*76)<111 and F(2*42*144,9*76)<18)
    check(F(2*20*361,9*76)<22 and F(2*20,9*76)<F(1,10))
    e=sum(F(c,j)**69*F(c-9,j-9)**40 for j in fam if j!=c)
    check(e<F(2,10**6) and 49*(4*e+2*e**2)<F(40000,100**4))
    # L1 mass ratio on [1,9] to [0,1]
    check(1215**10>2**102 and F(9,2)**10<2**22)
    check((F(124,10)*F(4729,10000)-F(22,10)-3)*74>18)
    print('TP2 PASS')
def compare():
    import cross86
    for a,b,d in [(0,0,0),(1,0,2),(0,3,1),(4,2,3),(13,7,9),(31,16,18),(69,35,39)]:
        for c in poles+five:
            N,H,t=hpoly(c,a,b,d)
            check([F(x,N) for x in H]==cross86.solve(c,a,b,d))
            check(one(c,a,b,d)==cross86.moments(c,a,b,d))
            for X in (0,1,9,18):
                U=c+1-X;V=c+81-9*X;A=8*(c-9)
                actual=(-1)**d*F(H[0]+H[1]*X+H[2]*X**2,N)
                rhs=F(V,c**a*A**(d+1)*(c-1))*sum(t[i]*F(U)**(i-b)*(X+(4*c-X**2)*(F(9*(d+1),V)+F(i,U))) for i in range(b+1))
                check(actual==rhs)
    for j in (1,9):
        for fam in (poles,five):
            check(prod(F(c-j,c) for c in fam[:3])==prod(F(c-j,c) for c in fam[3:]))
            print('product',len(fam),j,prod(F(c-j,c) for c in fam[:3]))
    print('independent comparison: 77 polynomials, 231 integrals, 308 evaluations PASS')

if __name__=='__main__':tp(100,poles);tp(99,five);compare()
