"""Structural checks for F122. Python 3.10+ only."""
from analytic122 import *
from itertools import product
def primerange(n):
    s=bytearray([1])*(n+1)
    for p in range(2,n+1):
        if s[p]:
            yield p
            for k in range(p*p,n+1,p):s[k]=0
@lru_cache(None)
def AB(j,b,d):
    # independent evaluation of both integrals by polynomial multiplication
    f=[0]*j+[1]
    for a in [1]*b+[9]*d:
        v=[0]*(len(f)+1)
        for i,c in enumerate(f):v[i]+=a*c;v[i+1]-=c
        f=v
    L=factorial(len(f))
    def I(x):return sum(c*(L//(r+1))*x**(r+1) for r,c in enumerate(f))
    return I(9),I(1)
def matrix(j,b,d):
    n=j+b+d
    vals=[]
    for i in (0,1):
        l=j-1+i
        q=(-1)**d*sum(comb(l+d-h,d)*comb(b+h,b)*9**h for h in range(l+1))
        f=sum((-9)**h*comb(j-1+i+h,h)*comb(n+i,b-h) for h in range(b+1))
        a=9**(j+d+i)*f
        vals.append((a,a+(-8)**(b+d+1)*q))
    return vals
def small():
    ps=list(primerange(260));counts=[0,0,0];bad=0;ends=[0,0]
    total=0
    for name,l,r in T+B+M3:
        v=tuple(map(int,name));a,b=AB(*v);x,y=tag(v)
        check(F(b,a)==F(y,x))
    for j,b,d in product(range(1,16),range(1,10),range(1,12)):
        n=j+b+d
        rows=matrix(j,b,d)
        (a,b0),(c,d0)=rows
        delta=abs(a*d0-b0*c)
        check(delta==9**(j+d)*8**(b+d+1)*comb(n,b)*comb(j+d,j))
        for p in ps:
            if p>n+5:break
            if p<5 or p*p<=n+1:continue
            t=j//p,b//p,d//p
            m=n//p-sum(t)
            counts[m]+=1
            check(delta%p**m==0 and delta%p**(m+1)!=0)
            if m==2:check(all(x%p==0 for row in rows for x in row))
            if m!=1:continue
            ends[0]+=j%p==0;ends[1]+=(n+1)%p==0
            alpha,beta=AB(*t);bad+=alpha%p==0
            check(alpha%p or beta%p)
            for v in range(p):
                z=a*v+b0*3**n;w=c*v+d0*3**n
                check((z%p==0 and w%p==0)==((alpha*v+beta*3**n)%p==0))
                check(gcd(z,w)%(p*p)!=0)
                total+=1
    print('carry 0,1,2',counts,'boundary cases',ends,'alpha zero',bad,'residues',total)
    check(min(counts+ends)>0 and bad)
def barrier():
    # n>=H, U=ceil(n^(.75)), w=U/ln(n); constants rounded outwards
    check(H>200**4 and 21<lo(H)<hi(H)<22)
    check(F(1,6)*(1+F(2,200))**3<F('.18'))
    check(2*U2*F(4,3)*(F('.18')+F(1,7))<F('.60'))
    check(F('.60')/F('.82')<F('.74'))
    check(1+hi(F(1,5))<F('-.60'))
    check(F(200**3,22)>300000)
    check(hi(2)<F('.01')*300000)
    check(F('1.75')*(3+F(2,300000))<F('5.26'))
    check(F('5.26')+F('.75')/21+F('1e-5')<6)
    check(F('1.95')/2800<F('.001') and F(22,200)+F('1.001')<F('1.12'))
    check(9*L2>F('6.2') and hi(20)<F('.2')*200**3)
    check(F(1,200)+F(1,H)<F('.06'))
    check(6*(F(1,200)+F(1,H))<lo(F(3,2)))
    print('avoidance constants PASS')
    # all h<=11, p>n/18, N<=.70n
    S=0
    for h in range(1,13):
        l=max(F(1,18),F(7,10*(h+1)));r=F(7,10*h)
        check(l*H>1423)
        err=max(F('3.9')*rt(r/H)[1],F(4,10**8)*r)
        S+=comb(h+2,3)*(r-l+err)/(l*lo(l*H))
    print('short menu reciprocal sum upper',ff(S)+1)
    check(S<F('7.4') and F('7.4')/(1-F(364*18,H))<F('7.41'))
    check(hi(F('0.000605'))<F('-7.41') and F('7.4')**30/factorial(30)<F('.000001'))
    check(364**3<H and H**2>10**6)
    print('polynomial length PASS')
def menu():
    # Check duplicate tags only once, including alpha=0. No prime outside this finite experiment is assumed.
    for n in [3000,10000,50000]:
        cnt=1;pre=0;num=0
        while cnt**4<n**3:cnt+=1
        choices=[1]*1800
        for p in primerange(n):
            if p<=cnt:continue
            roots=set()
            h=n//p
            for j in range(h):
                for b in range(h-j):
                    for d in range(h-j-b):
                        a,v=AB(j,b,d)
                        if a%p:roots.add(-v*pow(3,n,p)*pow(a,-1,p)%p)
            check(len(roots)<=comb(h+2,3))
            pre+=len(roots);num+=1
            for y in roots:
                for x in range(y,len(choices),p):choices[x]=0
        print('toy n',n,'p count',num,'classes',pre,'surviving residues in [0,1800)',sum(choices))
if __name__=='__main__':
    small();barrier();menu()
    print('F122 LOCAL PASS')

