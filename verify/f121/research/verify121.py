"""F121. Rational endpoint, prime and valuation checks. Python >= 3.10."""
from math120 import *
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
from io import BytesIO
from math import gcd
ROOT=Path(__file__).resolve().parents[1]
Z=F('.58070015')
C=F(5,3)
R0=F('.00334')
R=F('.19989978')
D=10**9
S=10**15
def ceil(x):return -floor(-x)
def upper(x):return F(ceil(x*S),S)
def ff(x):return floor(x*10**15)
def report(s,x):
    check(x>0)
    print(s,ff(x))
def archive(z):
    check(z.testzip() is None)
    for line in z.read('SHA256SUMS.txt').decode().splitlines():
        h,n=line.split('  ',1)
        check(sha256(z.read(n)).hexdigest()==h)
def finite():
    with ZipFile(ROOT/'reference/ATG_F120_v36.zip') as z:
        archive(z)
        for name in ['sieve120','sieve_alt']:
            ll=z.read('research/'+name+'.log').decode().splitlines()
            check(ll[-1]=='SIEVE PASS 2' and len(ll)==8)
            for i,(w,g,n) in enumerate([(858921916,203933709,2747),(715827916,234292255,2752)]):
                check(ll[1+3*i]==f'W0 {w} goal x2^48 {ceil(F(g,D)*(1<<48))} bands {n}')
        with ZipFile(BytesIO(z.read('reference/ATG_F119_v35.zip'))) as a:
            archive(a)
            rows=a.read('research/window119.log').decode().splitlines()
            best=2**52
            for i,line in enumerate(rows):
                cols=line.split()
                l,r,_,_,n,h,minimum,k=map(int,cols[:-1])
                check(l==100+i*2**26 and r==l+2**26-1 and n==2**26 and not h)
                check(cols[-1]=='PASS' and l<=k<=r)
                best=min(minimum,best)
            check(len(rows)==32 and r+1==H and best==5528886)
    print('F120 and F119 manifests OK, F119 scan blocks',len(rows),'minimum',best)
    for n in range(5,100):
        for Y in (3**n//2**n,1+3**n//2**n):
            a=(Y&-Y).bit_length()-1
            b=0
            while Y%3**(b+1)==0:b+=1
            check(n-b>=5)
            err=abs(F(Y)-F(3,2)**n)
            check(err>max(Z**n*(2*Z)**a,F('.58')**n*C**a))
            check(F(3,2)**b*max(Z**(n-b)*(2*Z)**(a+b),F('.58')**(n-b)*C**(a+b))<err)
    check(F(3,2)**5>2**2 and 3**5<2**8)
    check(2**60>F(3,2)**100+1)
    for base,fac in [(Z,2*Z),(F('.58'),C)]:
        check(base**5*fac**3<F('.79')**5)
    check(4*F('.79')**100*2**52 <best-2048)
    print('small k and finite overlap PASS')
def gamma(J,B,T):
    # lower endpoint up, upper endpoint down, 1.95 sqrt(u/W0) upward
    n=J+D; count=s=0
    check(n*T*H>3*D*D*(1423*751+3))
    for k in range(2,751):
        f=[k*i//n+1 for i in (J,B,D-B)]
        if sum(f)!=k+1:continue
        l=max(-(-i*S//(D*x)) for i,x in zip((J,B,D-B),f))
        v=n*S//(k*D)
        loss=-(-(9*D*S)//(T*H*k))
        err=max(isqrt((195*S)**2*3*n//(10000*T*H*k))+1,-(-4*S*n//(10**8*k*D)))
        g=v-l-loss-err
        if g>0:s+=g;count+=1
    return F(s,S),count
def rates(j,b,c,g):
    d=1-b;e=F(6,H)
    check(F('.36')<min(j,b,d) and max(j,b,d)<1 and 1<=c<=F('1.51'))
    for x in [j-e,j]:
        for y in [b-e,b]:
            for z in [d-e,d]:
                for t,h in [(F(1,20),1),(F(19,20),-1)]:
                    check(h*(x/t-y/(1-t)-z/(9-t))>0)
                    check(h*(8*x/(1+8*t)+y/t-z/(1-t))>0)
    r=1+j;v=10*j+8*b+1;w=8*j+8*b-1
    aa,bb=rt(v*v-36*j*r);cc,dd=rt(w*w+32*b*r)
    l,u=18*j/(v+bb),18*j/(v+aa)
    h,t=(w+cc)/(16*r),(w+dd)/(16*r)
    ent=r*hi(r)-sum(x*lo(x) for x in (j,b,d))
    P=ent+j*hi(u)+b*hi(1-l)+d*hi(9-l)
    Q=ent+j*hi(1+8*t)+b*hi(t)+d*hi(1-h)
    err=(60+2*hi(2*H+1))/H
    common=U3*max(0,1-2*(j+d)*c/3)+err
    check((1+j)*c/3+F(1,H)<2)
    return upper((P-g)*c/3+common),upper((Q-g)*c/3+common)
def tag(j,b,c,l,u,k,scale=F(1)):
    # verify [J/p,B/p,D/p,N/p] floors [k-1,0,0,k]
    l,u=F(l),F(u)
    x,y,z=[t*c/3 for t in (j,b,1-b)]
    e=F(6,H)
    check((k-1)*u<=x and x*scale+e<k*l)
    check(max(y,z)*scale+e<l)
    check(k*u+e<x+y+z and (x+y+z)*scale+e<(k+1)*l)
    check(l*l*H>2 and H*l>1423)
def main():
    finite()
    print('directed margins in natural units times 10^15')
    j,b,c,g=map(F,('.945947368','.472973684','1','.234292255'))
    d=1+R0+F(1,H)
    check(2*(j+1-b)*d<3)
    tag(j,b,c,'.326','.648',1,d);tag(j,b,c,'.218','.315',2,d)
    p,q=rates(j,b,c,g)
    report('unweighted',min(L2-p,lo(F(3,2)/Z)-q)-hi(8)/H)
    report('transition',lo(Z/F('.58'))-R0*hi(C/(2*Z)))
    j,b,c,g=map(F,('.682438777','.432334602','1.19990','.203933709'))
    tag(j,b,c,'.337','.672',1);tag(j,b,c,'.228','.272',2)
    p,q=rates(j,b,c,g)
    report('span',min(c*L2-p,c*L2-q)-2*(c-1-R)*U2-hi(8)/H)
    report('span condition',R*L2+lo(Z/F('.75'))/2)
    last=R0;least=1
    print('chart, bands, gamma lower, first and second lower margins [x10^15]')
    for i,line in enumerate(Path(__file__).with_name('charts.txt').read_text().splitlines(),1):
        L,U,J,B,T=map(int,line.split());l=F(L,10**8);u=F(U,10**8)
        check(l==last and u>l);last=u
        j,b,c=(F(x,D) for x in (J,B,T))
        tag(j,b,c,'.346','.648',1)
        g,num=gamma(J,B,T)
        p,q=rates(j,b,c,g)
        e=min(c,1+l)*L2-p-hi(8)/H
        f=min(lo(F(75,29))-q-max(0,c-1-x)*U2-x*hi(C)-hi(8)/H for x in (l,u))
        print(i,num,ff(g),ff(e),ff(f))
        least=min(least,e,f)
    check(last==F('.6') and i==45)
    report('least margin',least)
    report('sigma ceiling',F('1.63056225')+(3+F(5,M))*lo(Z))
    report('log product',F('.255839')-hi(F('.75')/Z))
    report('high sigma',F('.043522')+lo(Z)+F('1.5')/(3+F(5,M)))
    report('fixed content threshold',F('.25584')+lo(Z/F('.75')))
    report('two windows',F('.419')-F('.41893')-F('1.95')*(rt(F('.648')/H)[1]+rt(F('.315')/H)[1]))
    report('normalized product',F('.369098')-hi(F('.75')/Z)/L2)
    print('F121 CERTIFICATE PASS')
if __name__=='__main__':main()
