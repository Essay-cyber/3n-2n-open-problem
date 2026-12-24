"""Cross matrix obstruction, odd endpoint audit and grid bound. Python >= 3.10."""
from math120 import *
from math import factorial,gcd
from pathlib import Path
def h(v):
    return F(v,1000)
def label(z,x):
    a,b,d,q=[floor(y/x) for y in (*z,sum(z))]
    if q==a+b+d+1:return (a,b,d)
def integ(v,a):
    j,b,d=v
    return sum(F((-1)**(i+l)*comb(b,i)*comb(d,l)*9**(d-l)*a**(j+i+l+1),j+i+l+1) for i in range(b+1) for l in range(d+1))
def tag(v):
    q=sum(v)+1
    fac=lcm(*range(1,q+1))
    a=integ(v,9)*fac;b=integ(v,1)*fac
    check(a!=0 and b!=0 and a.denominator==b.denominator==1)
    return int(a),int(b)
def strip(t):
    t=abs(t)
    for i in range(2,193):
        while t%i==0:t//=i
    return t
def crossing():
    z=tuple(map(h,(1000,443,557)))
    v=tuple(x*F('.88') for x in z)
    edge=F(7,40)
    check(edge**2*M>3 and edge*M>1423 and 25*edge>2)
    cuts=sorted({t/i for t in (*z,sum(z),*v,sum(v)) for i in range(1,25) if edge<=t/i<=2}|{edge,F(2)})
    cnt=0;d=F(0)
    for l,u in zip(cuts,cuts[1:]):
        a=label(z,(l+u)/2);b=label(v,(l+u)/2)
        if a is None or b is None or a==b:continue
        P,Q=tag(a);R,S=tag(b);diff=P*S-R*Q
        if diff==0:continue
        for t in [P,R,diff]:check(strip(t)<edge*M)
        err=max(F('1.95')*rt(u/M)[1],F(4,10**8)*u)
        g=u-l-F(8,M)-err
        if g>0:
            print(l,u,a,b,down(g));cnt+=1;d+=g
    print('conflicting intervals',cnt,'log rate x1e9',down(d))
    check(cnt==12 and d>F('.30878'))
    sig=F('1.632');ht=F('.18')*(sig+U3/M)
    den=F('.0144')*sig/ell
    check((F('.114')-F(7,M))*L3>F('.12524'))
    check(2*F('1.557')*F('.88')+F(2,M)<3)
    val=F('.12524')+F('.36')*L2+F('.30878')
    match=F('.76')-F(8,M)-F('1.95')*rt(F('1.76')/M)[1]
    margin('common lower',match-F('.7598'))
    margin('det upper',F('.756')-2*(ht+den)-F('.82')*F('.20')*U2-U2/M)
    margin('product lower',val-F('.68355'))
    margin('product upper',F('.642')-2*(ht+den))
    margin('same pair',val-ht-den-F('.3625'))
def v3(x):
    if x==0:return 10**9
    e=0
    while x%3==0:x//=3;e+=1
    return e
def E(m,b,d,i):
    return sum((-9)**j*comb(m+i-1+j,j)*comb(m+b+d+i,b-j) for j in range(b+1))
def Q(m,b,d,i):
    return (-1)**d*sum(9**j*comb(m-1+i+d-j,d)*comb(b+j,j) for j in range(m+i))
def grid():
    c=F(15479,5000)
    check(14*c/3<15 and 3**8>3201)
    check(6441<3**8 and 4886<2*3**8 and 2000<2*3**8)
    check(13*c/3-3-7-8>-5)
    check(F(15479,10000)*81<126 and (3**20//2)*3>H)
    for k in range(20,221):
        m0=(3**k+1)//2
        n=(3*m0-13)*15479//15000
        t=n-479*n//15479+16
        check(n>=H and t==3*m0+3 and 3**(k-4)*126>n)
    for m in range(2,361):
        b=443*m//1000;d=557*m//1000;N=m+b+d
        e0,e1=E(m,b,d,0),E(m,b,d,1)
        q0,q1=Q(m,b,d,0),Q(m,b,d,1)
        det=comb(N,b)*comb(m+d,d)
        check(abs(e0*q1-9*e1*q0)==det)
        L=[];x=3
        while x<=N:
            L.append(N//x-m//x-b//x-d//x);x*=3
        check(v3(det)==sum(L) and min(v3(q0),v3(q1))>=L.count(2))
        check(min(v3(e0),2+v3(e1))<=sum(x>0 for x in L))
    print('grid: 201 large index checks, 359 determinant and layer checks')
    # Direct lower valuation near (3^k+1)/2 for small and medium k.
    for k in range(8,41):
        for r in range(0,13):
            m=(3**k+1)//2+r;b=443*m//1000;d=557*m//1000
            for j in range(0,1+k//2):
                for i in range(2):
                    A=m+b+d+i;y=b-j
                    s=sum(A//x-(A-y)//x-y//x for x in (3**l for l in range(1,k+1)))
                    check(s+2*j>=k-7-r)
    print('grid lower layers: k=8..40, r=0..12')
def direct():
    count=0
    for n in range(5,701):
        for Y in (3**n//2**n,1+3**n//2**n):
            for j in (1,2):
                a=2**n*Y-3**n
                check(gcd(a,3)==1 if Y%3 else a%3==0)
                check((a+3**(n-2*j))%2==0)
            if Y%2:continue
            v=(Y&-Y).bit_length()-1
            check(v*5<=3*n)
            count+=1
    print('small adjacent even endpoints',count)
    # Directly compute the normalized rows at small parameters.
    bins=[(0,0,0),(1,0,0)];counts=[0,0];hits=[0,0]
    for m in range(7,155):
        b=(443*m)//1000;d=(557*m)//1000;N=m+b+d
        es=[E(m,b,d,i) for i in range(2)]
        qs=[Q(m,b,d,i) for i in range(2)]
        n=3*m+4;s=b+d+1
        for p in range(5,N+1):
            if any(p%l==0 for l in range(2,isqrt(p)+1)) or p*p<=N+1:continue
            v=m//p,b//p,d//p
            if v not in bins or N//p!=sum(v)+1:continue
            j=bins.index(v);counts[j]+=1
            for Y in [3**n//2**n,3**n//2**n+1,(pow(3,n,p)-pow(3,n-2*j-2,p))*pow(2,-n,p)%p]:
                a=Y*2**n-3**n
                flags=[]
                for i in (0,1):
                    val=(-1)**s*2**(n-3*s)*Y*9**(m+d+i)*es[i]+3**n*qs[i]
                    flags.append(val%p==0)
                red=(a+3**(n-2*j-2))%p==0
                check(red==all(flags));hits[j]+=int(red)
    print('tagged primes and exact zeros',counts,hits)
    check(min(counts)>50)
if __name__=='__main__':
    crossing();grid();direct()
    print('F121 STRUCTURE PASS')