"""Explicit real and arithmetic estimates. All printed endpoints are directed, in 10^-9."""
from analytic44 import log,check,rt,F
from math import isqrt
from functools import lru_cache
def lo(x):return log(x)[0]
def hi(x):return log(x)[1]
def up(x):return -((-x*10**9)//1)
def dn(x):return x*10**9//1
M0=44739275
M1=3999999999
center=tuple(map(F,('.838','.338','.662')))
def ent(z,upper):
    a,b=(hi,lo) if upper else (lo,hi)
    return sum(z)*a(sum(z))-sum(v*b(v) for v in z)

def two_carries(x,y,M,K=2400,base=center,psi=False):
    # x <= (J,B,D)/M <= y
    n=sum(x);w=0;t=0;last=F(3);scale=10**14
    check(n*M>=1423*(K+1))
    for k in range(2,K+1):
        u=n/k
        idx=[int(k*v/sum(base)) for v in base]
        if sum(idx)!=k-2:continue
        l=max(a/(i+1) for a,i in zip(y,idx))
        if l>=u:continue
        check(l>=n/(k+1) and u<=last and l*M>=1423)
        last=l
        err=max(F('1.95')*rt(u/M)[1],4*u/10**8)
        if psi:
            err=max(F('0.94')*rt(u/M)[1],2*u/10**8)+max(F('0.94')*rt(l/M)[1],2*l/10**8)
        v=u-l-err
        if v>0:w+=int(v*scale);t+=1
    return F(w,scale),t

def envelope(rad,M):
    x=tuple(v-rad for v in center)
    y=tuple(v+rad for v in center)
    E=ent(y,True)
    j,u,d=x[0],x[1],y[2]
    v=10*j+9*u+d;r=j+u+d
    a,b=rt(v*v-36*j*r)
    low,high=18*j/(v+b),18*j/(v+a)
    P=E+j*hi(high)+u*hi(1-low)+d*hi(9-low)
    j,u,d=y[0],x[1],x[2]
    v=8*j+7*u-d;r=j+u+d
    a,b=rt(v*v+32*u*r)
    low,high=(v+a)/(16*r),(v+b)/(16*r)
    Q=E+j*hi(1+8*high)+u*hi(high)+d*hi(1-low)
    g,num=two_carries(x,y,M)
    t=(60+4*hi(2*M+1))/M
    # Choose G up to the first prime crossing exp(g*M).
    c=max(P,Q)-g+(6*rad+5*F(1,M))*hi(3)-3*(1-2*rad)*lo(2)+t
    d0=ent(x,False)-2*g-t
    d1=E-2*g+(6*rad+5*F(1,M))*(hi(2)+hi(3))
    print('M',M,'radius',rad,'count',num,'g>=',dn(g),'c<=',up(c),'d- >=',dn(d0),'d+ <=',up(d1),'d- -3c >=',dn(d0-3*c),'d- -4c >=',dn(d0-4*c))
    return c,d0,d1
def theta_err(u,M):
    return max(F('1.95')*rt(u/M)[1],4*u/10**8)

def mass(ranges,M):
    w=sum(b-a for a,b in ranges)
    r=sum(theta_err(b,M) for a,b in ranges)
    return w-r,w+r

def shifted_cost(j,b,d,M):
    c=b+d;r=j+c;x=(j,b,d)
    E=ent(x,True)
    v=10*j+9*b+d
    t,T=rt(v*v-36*j*r)
    low,high=18*j/(v+T),18*j/(v+t)
    u=8*j+7*b-d
    t,T=rt(u*u+32*b*r)
    left,right=(u+t)/(16*r),(u+T)/(16*r)
    P=E+j*hi(high)+b*hi(1-low)+d*hi(9-low)
    Q=E+j*hi(1+8*right)+b*hi(right)+d*hi(1-left)
    shift=F(1,M)
    g,num=two_carries(tuple(v-shift for v in x),x,M,3200,x,True)
    t=(60+4*hi(2*M+1))/M
    extra=max(0,3-2*(j+d))*hi(3)-g+t
    ep=P+extra-3*c*lo(2)
    eq=Q+extra-3*lo(2)
    print('j',j,'g>=',dn(g),'count',num,'ep<=',up(ep),'eq<=',up(eq))
    return max(ep,eq)

def answer(j,seg,M):
    b=F(1,3);d=1-b
    cap=shifted_cost(j,b,d,M)
    r=j+b+d
    (a,z),(f,s)=seg
    check(max(j,b+d)+3*F(1,M)<a<z<r-4*F(1,M))
    check(max(b,d,r/3)+3*F(1,M)<f<s<min(j,b+d)-3*F(1,M))
    w,u=mass(seg,M)
    check(w>2*cap and w>0 and max(z,s)<2)
    power=1-cap/w
    tail=2*(w/2-cap)**2/w
    dec=tail*M/(hi(2*M)*hi(10))
    print('lnW/M',dn(w),up(u),'excess',dn(w-cap),'ratio',dn(power),'count exponent',dn(tail),'digits',int(dec))
    return w,u,cap,dec

def test():
    for M in (M0,M1):
        R=F('0.001')
        c,low,high=envelope(R,M)
        check(c<F('.36') and low-3*c>F('.463') and low-4*c>F('.103') and high<F('1.56'))
        check(3*lo(F(4,3))>F('.86304') and 3*hi(F(4,3))<F('.86305'))
        check(high-6*lo(F(4,3))<-F('.166'))
        # log|q|/M < .401 from R<=exp(-.463 M).
        check(2*hi(F(2))/M+3*hi(F(4,3))+5*hi(F(4,3))/M-F('.463')<F('.401'))
        check(F(1,2)<(9*F('1.835'))/(F('12.09')+F('.020')) and 9*F('1.842')/F('12.06')<2)
        check(100*F(1,M)<F('.00001'))

        j=F('.84673')
        seg=[(F('1.19514'),F('1.8467299')),(F('.73172'),F('.8467299'))]
        if M==M1:
            w,u,cap,digits=answer(j,seg,M)
            check(w-cap>F('.43169'))
            check(F('.43169')>F('.861371')*F('.50116'))
            # F72 inner bands for every beta.
            h=F('.0982')*89/167
            b0=F('.4729');b1=F('.4732');t=F('.1964')
            check(2*b1+t+h+150*F(1,M)<F('1.19514'))
            check(max(b1+t+h,(1+2*b1+t+h)/3)+150*F(1,M)<F('.73172'))
            check(2*b0-h-150*F(1,M)>F('.89346'))
            width=1-t-2*h+(4*b1-1-t-4*h)/3
            check(width+700*F(1,M)+4*max(F('.94')*rt(F(2,M))[1],F('0.00000004'))<F('.861371'))
        j=F(5,6)
        seg=[(F('1.000001'),F('1.833332')),(F('.75'),F('.77944'))]
        w,u,cap,digits=answer(j,seg,M)
        if M==M0:
            check(w>F('.862') and F('.862')+hi(2*M)/M<F('.86201'))
            check(F('.862')-cap>F('.535') and cap<F('.862')*(1-F('.621')))
        else:
            check(F('.86270')<w<u<F('.86284') and w-cap>F('.54104'))
            check(1-cap/w>F('.6271') and digits>2125000)
            check(F('.86304')-u>F('.0002'))
    for M,bits in [(M0,98),(M1,103),(10**11,104)]:
        r=F(1,M)
        c,d,dmax=envelope(r,M)
        # A fully divided determinant has only one-carry layers plus 2,3 shifts.
        delta=(6*r+5*F(1,M))*hi(6)/2+rt(F(2,M))[1]*hi(2*M)
        a=3*lo(F(4,3))
        target=F(bits,1000)*(3+F(5,M))*hi(2)
        gap=min(a-delta,2*a-dmax)-target
        print('B sharp',bits,'delta<=',up(delta),'gap>=',dn(gap))
        check(gap>10*F(1,M))
    check(2*F('.86304')-F('1.56')>F('.166'))
    check(F('0.0055')+rt(F(2,M0))[1]*hi(2*M0)<F('0.010'))
    check(F('.36')*hi(2)+F('.401')-F('.86304') < -F('.212'))
    check(F('.36')*hi(3)-F('.463')*F('.88')+F('.463')/M0 < -F('.011'))
    check(F('.326')*(lo(3)+F('.401')/3)-F('.401')-F('.401')/M0 > F('.00072'))
    print('CROSS-INDEX PASS')
    print('F111 CERTIFICATE PASS')
if __name__=='__main__':test()
