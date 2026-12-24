"""F122. Python 3.10+, rational bounds. No external packages or network."""
from math120 import *
from verify121 import rates,gamma,ff,Z
from structure121 import tag,strip
from math import factorial, gcd
from pathlib import Path
from functools import lru_cache
C=10**9
zj,zu=F('.945947368'),F('.472973684')
T=[
    ('101','.16217','.17567'),('211','.10811','.12599'),
    ('311','.09267','.09888'),('422','.06487','.06999'),('312','.08109','.08783')]
B=[
    ('000',F(11,36),F('.326')),('101',F(11,72),F(11,54)),
    ('201',F(11,90),F(5,36)),('312',F(11,144),F(11,126)),
    ('212',F(5,54),F(11,108)),('413',F(11,180),F(11,162))]
M3=[('200',F(13,80),F(27,160))]
def labels(label,segments):
    lo1=hi1=0
    last=0
    print(label)
    for name,l,h in sorted(segments,key=lambda x:F(x[1])):
        l,h=F(l),F(h)
        check(last<=l and h-l>F(12,H))
        last=h
        v=tuple(map(int,name));a,b=tag(v);q=F(b,a)
        err=F(12,H)+max(F('1.95')*rt(h/H)[1],F(4,10**8)*h)
        lo1+=h-l-err;hi1+=h-l+err
        check(strip(a)<H*l and H*l>1423 and H*l*l>2)
        print(name,str(l),str(h),str(q),ff(h-l-err))
    print('mass lower',ff(lo1),'upper',ff(hi1)+1)
    return lo1,hi1
def bands(j,u,c,segments):
    x=[c*t/3 for t in (j,u,1-u,1+j)]
    for name,l,h in segments:
        y=list(map(int,name));y.append(1+sum(y))
        for t,b in zip(x,y):
            check(t>=b*F(h) and t<=(b+1)*F(l))
@lru_cache(None)
def chart(i):
    J,B=i*2000,i*1000
    j,b=F(J,C),F(B,C)
    bands(j,b,F(1),T)
    g,_=gamma(J,B,C)
    return rates(j,b,F(1),g)
def bonus():
    print('natural-log scales, lower bounds in 1e-15 units')
    l,h=labels('T',T)
    check(l>F('.0493') and h<F('.05'))
    bands(zj,zu,F(1),T)
    check(zj<2*(1-zu))
    data=[list(map(int,line.split())) for line in Path(__file__).with_name('bonus.txt').read_text().splitlines()]
    for r,t,a in [(3,2,70000),(5,3,150000),(17,10,200000)]:
        low=1;count=0
        for R,V,x,y,i in data:
            if (r,t)!=(R,V):continue
            check(x==a and x<y and 445000<=i<=470000)
            p,q=chart(i)
            m=min(L2+F(x,10**7)-p,lo(F(3,2)/Z)-q-F(r-t,t)*F(y,10**7))-hi(8)/H
            check(m>0)
            low=min(m,low);count+=1;a=y
        print('weight',r,t,'charts',count,'min',ff(low))
        check(a==500000)
    check(len(data)==71)
    for s,y,r in [('1.6','.007','1.5'),('1.56','.015',F(5,3)),('1.53','.02','1.7')]:
        check(F(s)+3*F(y)*F(r)>F('1.63056225'))
    l,h=labels('balance',B)
    check(l>F('.1148'))
    j,u=F(5,6),F(1,3)
    bands(j,u,F(1),B)
    l,h=labels('pure',M3)
    check(h<F('.0063'))
    j,u,c=F('1.08'),F('.48'),F('.9375')
    bands(j,u,c,M3)
    check(hi(F('.557')/Z)+h<0)
def gamma_exact(j,u,c):
    z=[j,u,1-u];r=1+j;g=0;count=0
    for k in range(2,751):
        f=[floor(x*k/r) for x in z]
        if sum(f)!=k-2: continue
        v=r/k;l=max(x/(a+1) for x,a in zip(z,f))
        check(l*c*H/3>1423)
        loss=max(F('1.95')*rt(3*v/(c*H))[1],F(4,10**8)*v)
        delta=v-l-9/(c*H*k)-loss
        if delta>0:g+=delta;count+=1
    print('gamma lower',ff(g),'bands',count)
    return g
def extra(j,u,c):
    j,u,c=map(F,(j,u,c));g=gamma_exact(j,u,c)
    d=1-u;e=F(6,H)/c
    check(F('.9')<c<=1 and F('.3')<min(j,u,d) and max(j,u,d)<F('1.1') and (1+j)*c/3+F(1,H)<2)
    for x in [j-e,j]:
        for y in [u-e,u]:
            for z in [d-e,d]:
                for t,h in [(F(1,20),1),(F(19,20),-1)]:
                    check(h*(x/t-y/(1-t)-z/(9-t))>0)
                    check(h*(8*x/(1+8*t)+y/t-z/(1-t))>0)
    r=1+j;v=10*j+8*u+1;w=8*j+8*u-1
    aa,bb=rt(v*v-36*j*r);cc,dd=rt(w*w+32*u*r)
    l,s=18*j/(v+bb),18*j/(v+aa)
    h,t=(w+cc)/(16*r),(w+dd)/(16*r)
    ent=r*hi(r)-sum(x*lo(x) for x in (j,u,d))
    p=ent+j*hi(s)+u*hi(1-l)+d*hi(9-l)
    q=ent+j*hi(1+8*t)+u*hi(t)+d*hi(1-h)
    err=U3*max(0,1-2*(j+d)*c/3)+(60+2*hi(2*H+1)+hi(8))/H
    a=(p-g)*c/3+err-c*L2
    b=(q-g)*c/3+err-L2
    print('a and b upper',ff(a)+1,ff(b)+1)
    return a,b
def balances():
    a,b=extra(F(5,6),F(1,3),1)
    check(a<F('.107593') and b<F('.098117'))
    a,b=extra('1.08','.48','.9375')
    check(a<0 and b<lo(F('.75')/F('.557')))
if __name__=='__main__':
    bonus()
    balances()
    print('F122 ANALYTIC PASS')

