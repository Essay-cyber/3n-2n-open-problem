from estimate72 import *
from uniform67 import s,step,bound
from itertools import accumulate
extra=[('J',F('.82110'),F('.34790'),F('.65210')),
       ('K',F('.83096'),F('.34226'),F('.65774')),
       ('T',F('.84117'),F('.33647'),F('.66353'))]
def covered(i,j,bl,bh):
    if i<=58:return F(0)
    h=F(256-i,i)*s/2
    l1=2*bh+s+h+F(150,M0)
    r1=min(1+j-F(4,M0),1+2*bl-h-F(150,M0))
    l2=max(bh+s+h,(1+2*bh+s+h)/3)+F(150,M0)
    r2=min(j-F(4,M0),2*bl-h-F(150,M0))
    check(l1>1+F(4,M0) and l2>F(7,10))
    return max(0,r1-l1-F(422,10**7))+max(0,r2-l2-F(422,10**7))-F(35,10**6)
def layer(i,bl):
    tag,g,z=step(i,bl)
    return (1-2*bl)*hi(3)+3*hi(F(3,4))+g+F(422*z,10**7)+F(700,M0)
def result(bl,bh):
    C=[F(0)]*257
    for name,j,b,d in rows[:2]+extra:
        check(b+d==1 and F(4,5)<j<F(9,10) and max(b,d)<=F(2,3))
        g,num,P,Q=cost(j,b,d)
        gain=min(1-2*bh,max(0,3-2*(j+d)))*lo(3)
        W=max(P,Q)-gain

        for i in range(59,257):C[i]=max(C[i],covered(i,j,bl,bh)-W)
    pp=list(accumulate([layer(i,bl) for i in range(1,257)],initial=F(0)))
    cc=list(accumulate(C))
    K0=256
    e=F(35,10**6);eta=(K0+1)*hi(K0+2)/M0
    margin=2*K0*e+(K0*hi(2)+hi(K0+1))/M0
    seed=pp[K0]/2+K0*(e+hi(3)/M0)
    mid=pp[K0//2]+margin
    ell=3*lo(F(3,4))-F(2,M0)
    out={}
    for r in [65,66,67,68,70,76,80,84,85,86,87,88,89,90,100,110,112,113,114,115,116,118]:
        l=K0-r
        delta=cc[l]-cc[r]
        left=pp[l]-(l-r)*ell+margin-delta
        out[r]=(delta,max(seed,mid,left)+eta,max(pp[K0]+margin,left))
    return out,C
def report():
    data=[result(F(b,10**6),F(b+20,10**6)) for b in range(472900,473200,20)]
    last=result(F(473199,10**6),F(473200,10**6))
    print('r rank gain-LB max-UB selected-UB conditional-UB')
    for r in data[0][0]:
        z=[a[r] for a,c in data]
        print(r,257-r,dn(min(q[0] for q in z)),up(max(q[1] for q in z)),up(last[0][r][1]),up(max(q[2] for q in z)))
    for r,exp in [(66,11),(67,1399),(80,18930),(87,27726),(88,28948),(89,28994)]:
        check(max(a[r][1] for a,c in data)<-F(exp,1000))
    check(last[0][88][1]<-29 and last[0][66][1]<-F(52,1000))
    check(max(a[114][2] for a,c in data)<-F(57988,1000))
    check(max(a[89][2] for a,c in data)<-F(30162,1000))
    print('c',[(i,dn(min(c[i] for a,c in data))) for i in [72,90,110,130,150,167,190,220,256]])
    # Direction diagnostic. For minimal Y, 3 does not divide Y.
    l,h=endpoints()
    star=(1-2*F('.4732'))*lo(3)+3*lo(F(3,4))-F(20,M0)
    def aft(i):return star+2*l-step(i,F('.4732'))[1]-F(844,10**7)-F(700,M0)
    for last,cap in [(187,F('.0012')),(188,F('.00001'))]:
        margin=min(bound(151,False),aft(last))-2*cap-2*hi(12)/M0
        print('switch 151..',last,'margin',dn(margin))
        check(margin>hi(2)/M0)
    print('F75--F76 PASS')
if __name__=='__main__':report()
