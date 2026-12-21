"""Rational interval certificates, stdlib only, Python 3.10+."""
from bounds50 import F,check,log,rt,M0
from functools import lru_cache
from math import isqrt
S=10**14
K=3200
def lo(r):return log(r)[0]
def hi(r):return log(r)[1]
def dn(r):return (r*10**9).__floor__()
def up(r):return (r*10**9).__ceil__()
def err(u):
    return max(F(94,100)*rt(u/M0)[1],2*u/10**8)
def common(j,b,d):
    # product of p over every selected power p^a with two carries
    x=(j,b,d); n=sum(x)
    total=0; last=F(3);count=0
    for k in range(2,K+1):
        u=n/k
        r=[(v/u).__floor__() for v in x]
        if sum(r)!=k-2:continue
        l=max(v/(f+1) for v,f in zip(x,r))
        check(l>=n/(k+1) and u<=last and l*M0>11)
        last=l
        v=u-l-F(3,k*M0)-2*err(u)
        if v>0:
            total+=(v*S).__floor__()
            count+=1
    return F(total,S),count
@lru_cache(None)
def cost(j,b,d):
    c=b+d; n=j+c
    check(n<2 and min(j,b,d)>F(1,5) and max(j,b,d)<1)
    E=n*hi(n)-j*lo(j)-b*lo(b)-d*lo(d)
    v=10*j+9*b+d;w=8*j+7*b-d
    a,z=rt(v*v-36*j*n)
    l,u=18*j/(v+z),18*j/(v+a)
    a,z=rt(w*w+32*b*n)
    r,t=(w+a)/(16*n),(w+z)/(16*n)
    check(F(1,20)<min(l,r) and max(t,u)<F(19,20))
    P=E+j*hi(u)+b*hi(1-l)+d*hi(9-l)
    Q=E+b*hi(t)+d*hi(1-r)+j*hi(1+8*t)
    g,num=common(j,b,d)
    tail=(60+2*hi(2*M0+1))/M0
    A=max(0,3-2*(j+d))*hi(3)+tail-g
    return g,num,P+A-3*c*lo(2),Q+A-3*lo(2)
def windows(j,b,d):
    c=b+d;n=c+j
    # intervals (lo M, hi M], with integer cutoff slack
    a=max(F('1.19514'),j+F(3,M0),c+F(3,M0)); z=min(F('1.89346'),n-F(4,M0))
    r=max(F('.73172'),b+F(3,M0),d+F(3,M0),n/3+F(3,M0))
    s=min(F('.89346'),j-F(3,M0),c-F(3,M0))
    def paid(x,y):
        return max(F(0),y-x-F(422,10**7)) if x<y else F(0)
    return paid(a,z),paid(r,s)
def show(name,j,b,d):
    g,num,P,Q=cost(j,b,d)
    U,V=windows(j,b,d)
    W=U+V-F(35,10**6)
    result=(g,P,Q,W,W-P,W-Q,U-F(35,10**6)-max(P,Q))
    print(name,'intervals',num, dn(g),up(P),up(Q),*(dn(v) for v in result[3:]))
    return result
base=F(1,3)
rows=[
('A',F('.84673'),base,2*base),
('B',F(5,6),base,2*base),
('C',F('.81'),F('.31'),F('.69')),
('D',F('.801'),F('.267'),F('.733')),
('E',F('.75'),F('.25'),F('.75')),
('F',F('.84274'),F(103,300),F(206,300)),
('G',F('.78934'),F('.39467'),F('.71066')),
('H',F('.77366'),F('.41366'),F('.72634')),
('I',F('.75'),F('.4432'),F('.75'))]
def endpoints():
    beta1=F('.4729'); beta2=F('.4732');s=F('.1964')
    h=F(89,167)*s/2
    a=2*beta2+s+h+F(150,M0);z=1+2*beta1-h-F(150,M0)
    r=(1+2*beta2+s+h)/3+F(150,M0);v=2*beta1-h-F(150,M0)
    check(a<F('1.19514') and z>F('1.89346') and r<F('.73172') and v>F('.89346'))
    check(beta2+s+h+F(150,M0)<F('.73172'))
    check(err(F(2))<F(211,10**7))
    X=F(2*M0)
    check(2001**3>X and rt(X)[0]>11)
    upper=(rt(X)[1]+2001*hi(X))/M0+err(rt(X)[1]/M0)
    check(upper<F(35,10**6))
    def pro(b):return 1-s-2*h+(4*b-1-s-4*h)/3
    low=pro(beta1)-F(844,10**7)-F(700,M0)
    high=pro(beta2)+F(844,10**7)+F(700,M0)
    print("prime-power loss",up(upper),"P lower/upper",dn(low),up(high),"upper log sqrt P",up(high/2))
    return low,high
if __name__=='__main__':
    low,high=endpoints()
    check(low>F('.860801') and high<F('.861371'))
    check(high*F('.501')<F('.43164'))
    check(2*F('.43160')+3*hi(F(3,4))-low<-F(1,2))
    check(1+F(1,M0)<F('1.19514') and F('1.89346')<2)
    print("case, intervals, g, Pcost, Qcost, W, W-Pcost, W-Qcost, Uonly")
    caps=[(43164,43164),(41806,44649),(30430,46865),(20387,54477),(14097,64480),
          (46922,46923),(58191,58189),(59242,59245),(64572,64572)]
    for row,(a,b) in zip(rows,caps):
        name,j,u,v=row
        g,P,Q,W,r,t,w=show(*row)
        check(r>F(a,10**5) and t>F(b,10**5))
        check(u+v>=1 and j+u+v<2 and F(b,10**5)+3*hi(F(3,4))<0)
        if name=='A':
            check(w>F('.31667'))
            w0=F('.766480598');a0=F('.334838190')
            check(W>w0 and max(P,Q)<a0 and w0-a0>F('.43164'))
            check(high+3*hi(F(3,4))<-F('.00167'))
            c0=2*(w0/2-a0)**2/w0
            check(c0>F('.006113') and w0>2*a0)
            decimal=F('.006113')*M0/(hi(F(2*M0))*hi(F(10)))
            check(decimal>465000)
            print("divisor tail coefficient LB",dn(c0),"decimal exponent floor",decimal.__floor__())
    print('F72--F74 PASS')

