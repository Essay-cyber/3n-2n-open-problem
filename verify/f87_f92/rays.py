"""Top residues of the five-pole denominators on two infinite parameter rays."""
from math import comb, gcd
from height import mul, check, den, five, v, hpoly
def components(p,B,D,b0,k):
    c=mul([comb(b0,i)*(-1)**i%p for i in range(b0+1)],
          [comb(D,i)*pow(9,D-i,p)*(-1)**i%p for i in range(D+1)])
    inds=[r for r in range(len(c)) if (2*B+r)%p**k==0]
    def J(j):
        return sum(c[r]*pow(j,2*B+r,p)*pow((2*B+r)//p**k,-1,p) for r in inds)%p
    print('prime',p,'terms (r, coeff)',[(r,c[r]%p) for r in inds],'J(1),J(9)',J(1),J(9))
    return J(1),J(9)
def check_data():
    check(components(11,35,39,35,2)==(3,5))
    check(components(7,324,361,323,3)==(5,3))
    t=sum(comb(39+i,i)*pow(4,i,11) for i in range(36))%11
    print('Taylor modulo 11',t,'binomial modulo 7',comb(684,323)%7)
    check(t==9 and comb(684,323)%7==5)
    for p,b0,m0,shift,first,c0 in [(11,35,74,0,1,121),(7,324,685,1,2,352)]:
        w=p**first
        b=b0*w-shift;m=m0*w-shift
        check(4729*m<=10000*b<=4732*m and 4729*m0<=10000*b0<=4732*m0)
        a=2*b-1;d=m-b
        def cost(c):
            B=8*(c-9)
            return a*v(c,p)+v(c-1,p)+(d+1)*v(B,p)+b*max(2*v(c-1,p),v(B,p)-v(9,p))
        z=[cost(c) for c in five]
        print('first admissible exponent',first,'M,b',m,b,'D_C valuations',z)
        check(z.count(max(z))==1 and z[five.index(c0)]==(2*a if p==11 else 3*(m+1)))
    print('RAYS PASS')
if __name__=='__main__':check_data()
