"""F123. All checks use exact fractions and directed endpoints. Python 3.10+."""
from math120 import *
from math import gcd
def out(label,l,u):
    print(label, floor(l*10**12), -floor(-u*10**12), 'in units 1e-12')
T=[('422',6487,6999,421,674398629),('312',8109,8783,-1459,15411789),
   ('311',9267,9888,-5,177147),('211',10811,12599,-7,24057),('101',16217,17567,25,729)]
a,b=rt(F(89))
al,ar=(36-3*b)/5,(36-3*a)/5
bl,br=(36+3*a)/5,(36+3*b)/5
def cyl(digits):
    p,q,P,Q=0,1,1,0
    for t in digits:p,P,q,Q=t*p+P,p,t*q+Q,q
    return sorted([F(p,q), F(p+P,q+Q)])
def cycle(A,B,D):
    start=A,B,D
    ds=[]
    for step in range(20):
        l,h=sorted([(A+B*s)/D for s in (a,b)])
        check(0<l<h<1 and floor(1/l)==floor(1/h))
        t=floor(1/l); ds.append(t)
        z=A*A-89*B*B
        A,B,D=A*D-t*z,-B*D,z
        g=gcd(A,B,D)*(1 if D>0 else -1)
        A,B,D=A//g,B//g,D//g
        if step!=19: check((A,B,D)!=start)
    check((A,B,D)==start and max(ds)==56)
    print('quadratic cycle', *ds)
    return ds
def words():
    L,R=cycle(-24,3,5),cycle(-26,3,5)
    check(L==R[-6:]+R[:-6]) # phase for these two particular orientations
    for ds,x,y,e in [(L[:5],bl-12,br-12,900),(R[:6],2-ar,2-al,40)]:
        l,h=cyl(ds)
        print('strict cylinder', l,h)
        check(l<x-F(e,H)<y+F(e,H)<h)
    check(L[5]==10 and (L[:5][::-1]+[10]+R[:6])==[1,6,6,6,1,10,2,5,1,4,3,3])
    check(5*(br-al+F(900,H))<57 and 57*40<48**2 and 57*900<227**2)
def fg(l,h):
    y,z=sorted((abs(l-1),abs(h-1)))
    return (5*lo(l)+2*lo(y)+4*lo(9-h))/18,(5*hi(h)+2*hi(z)+4*hi(9-l))/18
def analytic():
    c=[F(t,18) for t in (5,2,4)];r=sum(c)
    xl,xh,yl,yh=[x*5/11 for x in (al,ar,bl,br)]
    check(F('.69')<xl<xh<F('.7') and F('5.84')<yl<yh<6)
    for x,sgn in [(F('.6'),1),(F('.8'),-1),(F(5),1),(F(7),-1)]:
        for j in (c[0],c[0]-F(2,H)):
            for u in (c[1],c[1]-F(1,H)):
                for v in (c[2],c[2]-F(1,H)):
                    check(sgn*(j/x+u/(x-1)-v/(9-x))>0)
    check(c[0]-F(2,H)>F('.27') and c[0]+c[1]-F(3,H)>F(1,3))
    check(F('3.2')/(c[0]-F(1,H))<12 and 18*(r+F(2,H))<F('11.01'))
    for x,var,d,m,goal in [(1,3,50,412,40),(9,300,25,8100,900)]:
        check(18*(9+10*x+2*x*x)+F('11.01')*var<m)
        check(12*x+F(11*m,5*d)+1<goal)
    e=r*lo(r)-sum(x*hi(x) for x in c); E=r*hi(r)-sum(x*lo(x) for x in c)
    f1,f2=fg(xl,xh);f3,f4=fg(yl,yh)
    gapLo,gapHi=f3-f2,f4-f1
    out('gap',gapLo,gapHi)
    err=(40+2*hi(H))/H
    check(gapLo-err>F('.68367') and gapHi+err<L2-F('.00947') and hi(100*H)<H*F('.00947'))
    z,Z=e+f1-U2,E+f2-L2
    out('entropy',e,E);out('first rate before G',z,Z)
    lowG=highG=0;cnt=0
    for k in range(2,1001):
        fs=[floor(k*x/r) for x in c]
        if sum(fs)!=k-2:continue
        l=max(x/(t+1) for x,t in zip(c,fs));u=r/k
        check(l>=r/(k+1) and l*H>1423 and l<u)
        er=F('1.88')*rt(u/H)[1]+F('4e-8')*u
        lowG+=max(0,u-l-F(3,k*H)-er);highG+=u-l+er
        if u-l-F(3,k*H)-er>0:cnt+=1
    u=r/1001
    highG+=u+F('.94')*rt(u/H)[1]+F('2e-8')*u
    print('positive G terms',cnt);out('G/n',lowG,highG)
    check(lowG>F('.06994164') and highG<F('.072157'))
    # integer bracket for H^(1/3); decreasing bounds apply for all larger n
    check(1290**3<H<1291**3)
    small=hi(H)/1290**2+2*F('1.001')*rt(F('.612')/H)[1]+F(20,H)
    check(small<F('.000047') and hi(1423)+hi(9)<10)
    check(F('.94')/1290<F('.001') and F('.94')/rt(F('.61')*H)[0]<F('.001'))
    dmax=F('1.001')+5*F('.612')*(F('.612')+F(1,1290))+F(20,1290**2)
    check(3*hi(1290)/1290+F('2.002')*rt(F('.612')/1290)[1]+F(20,1290**2)<F('.062'))
    check(dmax+F('.062')<3)
    err=(100+10*hi(H))/H
    check(err<F('1.5e-7'))
    tailLo=z-highG-small-err;tailHi=Z-lowG+err+hi(12)/H
    qLo=e-Z-highG-2*err-hi(12)/H-F(3,1290)
    qHi=E-z-lowG+2*err
    out('ln(q0)/n',qLo,qHi);out('tail+match',tailLo,tailHi)
    check(qLo>F('.3812') and qHi<F('.3858'))
    check(tailLo>F('.10530') and tailHi<F('.107572'))
    check(E-2*lowG+err<F('.49335') and Z-lowG<F('.10757167'))
    check(F('0.633233')-2*F('.06994164')+err<F('.49335'))
    # analytic elementary prefactors
    check(3*F('.28')*rt(r/(F('.27')*F('.11')*F('.22')))[1]<10)
    check(8*81*10*100*5*4<2*10**7)
def incidence():
    d=F('.0035');cap=0
    for code,l,r,b,q in T:
        check(gcd(b,q)==1 and H*l>1423*10**5)
        for t in (q,q-b):
            for z in range(2,193):
                while t%z==0:t//=z
            check(t*10**5<H*l)
        u=(1+d)*r/10**5
        cap+=u-F(l,10**5)+max(F('3.90')*rt(u/H)[1],F(4,10**8)*u)
    out('T pool vs lower',cap,F('.06')-2*d*U3)
    check(cap<F('.05155') and F('.06')-2*d*U3>F('.05230'))
    check(199*lo(1+d)>U2)
    # full V with changes removed
    D=F('.0004');c=F('.00025')
    check(D*F(11,18)+F(3,H)<c)
    check(c*(1+hi(F('.612')/c))+F('1.01')*c<F('.0025'))
    check(5*(F('.105')-F('.005'))-10*D*U3>F('.49335'))
    check(1734*lo(1+D)>U2)
    check((F('.633233')-2*F('.06994164')+F('1.5e-7'))*(1+F(1,H))<F('.49335'))
    check(F(2,1000)*(9+hi(2000))<F('.05'))
    check(1/(3*F('.95'))+F('.001')*U3/F('.95')**2 < F(1,2))
    check(F('.00001')*H>hi(20))
    for threshold,m in [('.103','.00031'),('.105','.00431')]:
        c=F('.107572')-F(threshold)
        check(H*(F('.00946')-2*c-F(m))>hi(3))
    check(5*F('.1')-10*D*U3>F('.49560'))
    print('incidence and unique convergent PASS')
if __name__=='__main__':
    words();analytic();incidence();print('F123 exact bounds PASS')
