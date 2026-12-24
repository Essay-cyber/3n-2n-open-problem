"""Effective bounds for F112. Python 3.10+, no nonstandard libraries."""
from boxes112 import boxes,MLOW,F,lower as lo,upper as hi,rt,check,dn,up
from certify import M0,M1
M=MLOW
def gap(v):
    j,u,d=map(F,v)
    w=10*j+9*u+d
    a,b=rt(w*w-36*(j+u+d)*j)
    l,h=18*j/(w+b),18*j/(w+a)
    P=j*hi(h)+u*hi(1-l)+d*hi(9-l)
    z=F('.6096')
    H=j*lo(1+8*z)+u*lo(z)+d*lo(1-z)
    check(u+d>=1 and F(1,20)<l<h<F(19,20))
    return H-P+3*(u+d-1)*lo(2)-(50+hi(M))/M
def run():
    C,d3,d4,top,g,num,gmax,joint=boxes()
    check(C<F('.34004') and d3>F('.50397') and d4>F('.164') and top<F('1.53943'))
    check(gmax<F('.00491') and joint<F('.34479'))
    check(3*lo(F(4,3))>F('.86304') and 3*hi(F(4,3))<F('.86305'))
    check(F('.86304')*2-top>F('.1866'))
    check(M0*F('.88')-1>M)
    check(hi(64)/M<F('.00001') and hi(1024)/M<F('.00001'))
    check(2*F('.5039')>3*hi(F(4,3))+5*hi(F(4,3))/M)
    check(F('.86304')-F('.34004')>F('.50397'))
    check(3*hi(F(4,3))+5*hi(F(4,3))/M-F('.5039')+hi(2)/M<F('.401'))
    # Fractional part of k/3 costs at most one unit in M'.
    for limit,coef in [('.28058','.34004'),('.28414','.34479')]:
        diff=F(limit)*lo(3)-(1-F(limit)/3+F(1,M0))*F(coef)-hi(1024)/M0
        print('cutoff',limit,'margin >=',dn(diff))
        check(diff>0)
    check(hi(4)+F('.00491')*(M0+1)<F('.28')*M0*lo(2))
    check(2*F('.08')*hi(3)+hi(10)/M0<F('.1866')*(1-F('.08')/3-F(1,M0)))
    check(11*F('.001')*hi(6)/2+rt(F(2,M))[1]*hi(2*M)<F('.015'))
    check(5*hi(F(4,3))/M+3*hi(F(4,3))-F('.463')+hi(2)/M<F('.401'))
    for t in (F('.32472'),F('.32473')):
        # log qL_m + .463M', divided by M, with bounds on the sawtooth.
        l=t*lo(3)-(1-t/3+F(1,M0))*(3*hi(F(4,3))-F('.463'))-(5*hi(F(4,3))+hi(2))/M0
        h=t*hi(3)-(1-t/3-F(1,M0))*(3*lo(F(4,3))-F('.463'))
        print('coarse',t,dn(l),up(h))
        check(h<0 if t==F('.32472') else l>0)
    v=list(map(F,('.83789','.33855','.66212')))
    for a,c in zip(v,map(F,('.838','.338','.662'))):
        check(a-1/F(M0)>c-F('.001'))
        check(a<(c+F('.001'))*(1-F('.0039')/3-1/F(M0)))
    def deficit(p,offset):
        return (offset+hi(2*M)/lo(p))/M
    def signed(v):
        j,b,d=v
        # For the underlying unscaled binomial matrix the determinant is a multinomial.
        return 3*(b+d-1)-deficit(2,8),2*(j+d)-3-deficit(3,9)
    A,B=signed(v)
    a=gap(v)
    print('fixed excess2, excess3, slope >=',dn(A),dn(B),dn(a))
    check(A>F('.002') and B>F('.00001') and a>F('.00019'))
    check(F('.00019')*M0>hi(400))
    check(F('.002')>F('.0034')*(hi(3)/lo(2)-1)+1/F(M0))
    y=list(map(F,('.839','.339','.663')))
    A,B=signed(y)
    gap0=gap(y)
    print('moving excess2, excess3, slope >=',dn(A),dn(B),dn(gap0))
    check(A>F('.00599') and B>F('.00399') and gap0>F('.00294'))
    check((F('.00294')-F('.0039')*hi(2))*M>hi(400))
    for k in [F('.0039'),F('.00655')]:
        gain=min(k,F('.00599'))*lo(2)+min(k,F('.00399'))*lo(3)-2*k*hi(3)+2*min(F('.00294'),k*lo(2))
        print('moving positive cone', k, 'margin >=',dn(gain))
        check(gain*M>hi(16))
    for w,r in [(F('.851'),F('.00655')),(F('.35'),F('.28414'))]:
        # W selected among the full family of primes at n.
        err=hi(2*M0)/M0
        margin=3*lo(F(4,3))-w-err-r*hi(6)
        print('scaled CF simultaneous',w,r,'margin >=',dn(margin))
        check(margin*M0>hi(4) and err<F('.000001'))
        check(w+err+r*hi(3)+hi(2)/M0 < (3-r)*lo(2))
    check(F('.851')-F('.326437435')>F('.52456'))
    check(F('.851')-F('.321615443')>F('.52938'))
    check(F('.35')-F('.326437435')>F('.02356'))
    check(F('.35')-F('.321615443')>F('.02838'))
    check(F('.36')*hi(6)<3*lo(F(4,3))-hi(2)/M0)
    check(F('.86284')+F('.00011')*hi(6)+hi(2)/M0<3*lo(F(4,3)))
    check(F('.861371')+F('.00093')*hi(6)+hi(2)/M0<3*lo(F(4,3)))
    from certify import mass
    # A subset of the full two prime bands at n.
    zones=[(F('1.00070'),F('1.833332')),(F('.75'),F('.77944'))]
    v1=F('.83789');v2=F('.33855');v3=F('.66212')
    check(max(v1,v2+v3)+F(2,M0)<zones[0][0] and zones[0][1]<v1+v2+v3-F(4,M0))
    check(max(v2,v3,(v1+v2+v3)/3)+F(2,M0)<zones[1][0])
    check(zones[1][1]<min(v1,v2+v3)-F(3,M0))
    mw,mu=mass(zones,M0)
    check(mw>F('.851') and hi(2*M0)/M0<F('.000001'))
    print('trimmed log mass per M >=',dn(mw))
    check(F('.0039')/(1-F('.0039')/3-F(1,M0))<F('.00655'))
    check(F('.36')*hi(3)+hi(2)/M0 < (3-F('.36'))*lo(2))
    print('F112 BOUNDS PASS')
if __name__=='__main__':run()
