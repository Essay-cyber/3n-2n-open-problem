"""Rigorous endpoint checks for F113. Run with Python 3.10+, standard library."""
from certify import F,check,rt,lo,hi,up,dn,M0,M1,two_carries,ent,shifted_cost
from math import isqrt
from functools import lru_cache
hi=lru_cache(None)(hi)
Y=tuple(map(F,('.83789','.33855','.66212')))
K=165
def real(M):
    j,b,d=Y
    r=sum(Y);E=ent(Y,True)
    a=10*j+9*b+d
    low,high=rt(a*a-36*j*r)
    t,T=18*j/(a+high),18*j/(a+low)
    a=8*j+7*b-d
    low,high=rt(a*a+32*b*r)
    z,Z=(a+low)/(16*r),(a+high)/(16*r)
    check(F('.05')<t<T<F('.95') and F('.05')<z<Z<F('.95'))
    g,num=two_carries(tuple(v-F(1,M) for v in Y),Y,M,3200,Y,True)
    check(2*(j+d)-3>F(9,M) and 3*(b+d-1)>F(8,M))
    base=E-g-3*lo(2)+(60+4*hi(2*M+1))/M
    cp=base+j*hi(T)+b*hi(1-t)+d*hi(9-t)
    cq=base+j*hi(1+8*Z)+b*hi(Z)+d*hi(1-z)+3*(b+d-1)*hi(2)
    print('profile',M,'intervals',num,'gamma',dn(g),'P,Q',up(cp),up(cq))
    detcap=ent(Y,True)-2*g+F('.00201')*hi(2)+F('.00002')*hi(3)
    print('det upper',up(detcap))
    check(detcap-(F('1.491125676') if M==M0 else F('1.501443103')) < (F('.031751') if M==M0 else F('.012528')))
    return max(cp,cq)
def pool(M):
    r=sum(Y)
    cuts=sorted({y/i for y in (*Y,r) for i in range(1,K+2) if y/i>=r/(K+1)})
    check(cuts[0]==r/(K+1) and cuts[-1]==r)
    check(cuts[0]*M>1423 and cuts[0]**2*M>2 and r+F(1,M)<2)
    n=0;length=err=cost=F(0);values={}
    for l,u in zip(cuts,cuts[1:]):
        x=(l+u)/2
        j,b,d=(t//x for t in Y)
        h=r//x
        if h-j-b-d!=1:continue
        check(j>=d and h<=K and h>=1)
        check((u-l)*M>4)
        # A bad prime divides a nonzero integer bounded by h! 9^h.
        # Use sum(log i) to avoid very large log inputs.
        if h not in values:values[h]=sum(hi(i) for i in range(1,h+1))+h*hi(9)
        n+=1
        length+=u-l-F(4,M)
        err+=max(F('1.95')*rt(u/M)[1],F('0.00000004')*u)
        cost+=values[h]/M
    total=length-err-cost
    print('pool',M,'segments',n,'width',dn(length),'theta',up(err),'omitted',up(cost),'total',dn(total))
    return total
def run():
    for M,cap,goal,frac in ((M0,F('.330015'),F('.67197'),F('.7786')),(M1,F('.325560'),F('.67455'),F('.7816'))):
        c=real(M)
        check(c<cap)
        b=shifted_cost(F(5,6),F(1,3),F(2,3),M)
        check(b<(F('.326437435') if M==M0 else F('.321615443')))
        w=pool(M)
        e=hi(2*M)/M
        l=3*lo(F(4,3));u=(3+F(5,M))*hi(F(4,3))
        check(l-12*e>F('.86304') and u<F('.863047'))
        # 19 consecutive packets, each used exactly 11 times.
        check(w>F(19,11)*u+19*e)
        check(F('.86304')-F(11,19)*cap>goal)
        check(1-F(11,19)*cap/F('.86304')>frac)
        check(F('.86304')-F('.36')*hi(6)>0)
        # Prefix sequence of 337 products. One more step than the last valid index.
        check(u+336*hi(2)/700+e<w)
        check(336*lo(2)/700-cap-12*e>0)
        check(l-hi(2)/700-hi(24*M)/M>F('.86205'))
        check(F('.86304')-F('.36')*hi(6)>F('.217'))
        print('menu',M,'log/m',dn(F('.86304')-F(11,19)*cap),'ratio',dn(1-F(11,19)*cap/F('.86304')),'grid',dn(l-hi(2)/700-hi(24*M)/M))
    T=F(1,M0)
    check(F('1.000001')*(1-F('.25')/3-T)>F(11,12))
    check(F('.75')*(1-F('.25')/3-T)>F(2,3))
    check(F('1.833332')+3*T<F(11,6))
    check(F('1.000001')*(1-F('.242')/3-T)>sum(Y)/2)
    check(F('.75')*(1-F('.242')/3-T)>max(Y[1],Y[2],sum(Y)/3))
    check(F('1.833332')+3*T<sum(Y))
    check(F('.77944')<min(Y[0],F(5,6))-2*T)
    check(F('.75')*(1-F('.36')/3-T)>F('.659'))
    check(F('1.000001')*(1-F('.36')/3-T)>F('.77944'))
    check(2*F('.326437435')/lo(F('.68')*M0)<F('.038'))
    # Geometric argument showing small evaluation gcd is locally feasible.
    check(F('.002')*M0>50)
    check(F('.002')*lo(2)>F('.0034')*hi(F(3,2))+hi(2)/M0)
    check(F('.00201')*hi(2)+hi(2*M0)/M0<F('.001395'))
    gap=F('.0039')*lo(F(3,2))-hi(6)/M0-F('.001395')
    check(gap>F('.000186'))
    X=2*M1
    check(2000**3>=X and X>=1423**2)
    loss=(F('2.002')*rt(F(X))[1]+2*hi(X)/lo(2)*2000)/M1
    check(loss<F('.000080') and gap-loss>F('.000106'))
    bound=0
    for m in range(2,1424):
        if all(m%j for j in range(2,isqrt(m)+1)):bound+=hi(m)
        check(bound<=2*m)
    print('reverse bounds',dn(gap),up(loss),dn(gap-loss))
    print('F113 BOUNDS PASS')
if __name__=='__main__':run()
