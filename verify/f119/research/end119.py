from prime119 import *
UNIT=10**9
S=10**15
CONFIG={}
def ceil(x,y):
    return -(-x//y)
def floor15(x):
    return x.numerator*S//x.denominator
def upper15(x):
    return -floor15(-x)
def lower2(x): # x >=1
    check(x>=1)
    return log(x)[0]/U2
def upper2(x):
    check(x>=1)
    return log(x)[1]/L2
def prime(H,K,J,B,C):
    R=UNIT+J;D=UNIT-B
    check(R*C*H>=3*UNIT**2*(1423*(K+1)+3))
    g=count=0
    for k in range(2,K+1):
        t=[(k*x)//R+1 for x in (J,B,D)]
        if sum(t)!=k+1:continue
        l=max(ceil(x*S,UNIT*y) for x,y in zip((J,B,D),t))
        u=R*S//(k*UNIT)
        loss=ceil(9*UNIT*S,C*H*k)
        r=isqrt((195*S)**2*R*3//(10000*C*H*k))+1
        err=max(r,ceil(4*R*S,10**8*k*UNIT))
        gain=u-l-loss-err
        if gain>0:
            g+=gain
            count+=1
    return F(g,S),count
def bounds(name,J,B,C):
    H,K,_,_=CONFIG[name]
    j,b,c=[F(i,UNIT) for i in (J,B,C)]
    d=1-b;R=1+j
    check(all(F(36,100)<x<1 for x in (j,b,d)) and 1<=c<=F(151,100))
    g,count=prime(H,K,J,B,C)
    V=10*j+9*b+d;W=9*j+8*b-R
    v0,v1=rt(V*V-36*j*R)
    w0,w1=rt(W*W+32*b*R)
    l,u=18*j/(V+v1),18*j/(V+v0)
    r,t=(W+w0)/(16*R),(W+w1)/(16*R)
    check(0<l<=u<1 and 0<r<=t<1)
    E=R*log(R)[1]-sum(x*log(x)[0] for x in (j,b,d))
    P=E+j*log(u)[1]+b*log(1-l)[1]+d*log(9-l)[1]
    Q=E+b*log(t)[1]+d*log(1-r)[1]+j*log(1+8*t)[1]
    check(min(P,Q)>g)
    e=(60+2*log(2*H+1)[1])/H
    common=log(3)[1]*max(0,1-2*(j+d)*c/3)+e
    p=((P-g)*c/3+common)/L2
    a=((Q-g)*c/3+common)/L2
    return F(upper15(p),S),F(upper15(a),S),c,g,count

CONFIG['new']=(H,1000,None,None)
# H=2^31+100. Verify exponents at the threshold, including the c-t term.
def main():
    print('kappa r p_upper q_upper slack_lower [units 1e-15 for last 3]; b/m upper [1e-9]')
    for lam,r,vec in [
        ('1','.20099',(681747979,432779298,1200990883)),
        ('.75','.21551',(642857141,428571427,1223771875)),
        ('.171','.22548',(612008262,387991737,1225473650)),
        ('0','.38839',(480448752,400058690,1388387445)),
        ('-1','.48194',(382118356,382118356,1490000001))]:
        p,q,c,g,num=bounds('new',*vec)
        u=F(r);t=1+u
        rhs=1+F(lam)*u if lam!='-1' else t*lower2(F(3,2))
        gap=min(c-p,t-p,rhs-q-max(0,c-t))
        print(1-F(lam) if lam!='-1' else 'adjacent',r,upper15(p),upper15(q),floor15(gap),up9(u/t))
        check(gap>F(1,10**8))
        j,b,c=(F(v,UNIT) for v in vec);v=1-b;e=F(6,H)
        check(min(j,b,v)-e>F('.35') and (1+j)*c/3+F(1,H)<2)
        for y,sg in [(F(1,20),1),(F(19,20),-1)]:
            for dj in [j-e,j]:
                for db in [b-e,b]:
                    for dd in [v-e,v]:
                        check(sg*(dj/y-db/(1-y)-dd/(9-y))>0)
                        check(sg*(8*dj/(1+8*y)+db/y-dd/(1-y))>0)
    check(F('.48194')/F('1.48194')<F('.32521'))
    check(F('.6732')*3200000000>H)
    print('F119 ENDPOINT PASS')
if __name__=='__main__':main()
