"""F114. Python 3.10+, standard library. All decimals are rationals.
Run from research. Must also run finite114.cpp for the low range.
Printed bounds in units of 10^-9 unless otherwise specified."""
from certify import F,check,rt,lo,hi,up,dn,M0,M1,two_carries,ent
from functools import lru_cache
from pathlib import Path
hi=lru_cache(None)(hi)
Y=tuple(map(F,('1','.443','.557')))
K=190
CUT=300_000_000
def real(M):
    j,b,d=Y
    r=sum(Y)
    a=10*j+9*b+d
    low,high=rt(a*a-36*j*r)
    t,T=18*j/(a+high),18*j/(a+low)
    a=8*j+7*b-d
    low,high=rt(a*a+32*b*r)
    z,Z=(a+low)/(16*r),(a+high)/(16*r)
    check(F('.05')<t<T<F('.95') and F('.05')<z<Z<F('.95'))
    g,num=two_carries(tuple(v-F(1,M) for v in Y),Y,M,3200,Y,True)
    check(2*(j+d)-3>F(9,M) and b+d==1 and j==1)
    # Sign of derivative near endpoints, also for the rounded exponents
    for A,B,D in [(j-2*F(1,M),b,d),(j,b-F(1,M),d-F(1,M))]:
        for t0,sg in [(F(1,20),1),(F(19,20),-1)]:
            check(sg*(A/t0-B/(1-t0)-D/(9-t0))>0)
    for A,B,D in [(j-2*F(1,M),b-F(1,M),d),(j,b,d-F(1,M))]:
        for t0,sg in [(F(1,20),1),(F(19,20),-1)]:
            check(sg*(8*A/(1+8*t0)+B/t0-D/(1-t0))>0)
    base=ent(Y,True)-g-3*lo(2)+(60+4*hi(2*M+1))/M
    cp=base+j*hi(T)+b*hi(1-t)+d*hi(9-t)
    cq=base+j*hi(1+8*Z)+b*hi(Z)+d*hi(1-z)
    a=cp-(3+F(5,M))*lo(F('.5805'))
    b=cq+(3+F(5,M))*hi(F(4,3))
    c=max(a,b)+hi(2)/M
    print('real',M,'count',num,'gamma',dn(g),'P Q',up(cp),up(cq),'relative',up(a),up(b),'cap',up(c))
    return c
def pool(M):
    r=sum(Y)
    cuts=sorted({y/i for y in (*Y,r) for i in range(1,K+2) if y/i>=r/(K+1)})
    check(cuts[0]==r/(K+1)>F(1,96) and cuts[-1]==r)
    check(cuts[0]*M>1423 and cuts[0]**2*M>2+F(1,M) and r==2)
    length=err=cost=F(0);values={};bands=[]
    for l,u in zip(cuts,cuts[1:]):
        x=(l+u)/2
        j,b,d=(t//x for t in Y)
        h=r//x
        if h-j-b-d!=1:continue
        check(j>=d and 1<=h<=K)
        if h not in values:values[h]=sum(hi(i) for i in range(1,h+1))+h*hi(9)
        bands.append((l.numerator,l.denominator,u.numerator,u.denominator))
        cost+=values[h]/M
        # A negative lower bound is still valid for an empty interval.
        length+=u-l-F(4,M)
        err+=max(F('1.95')*rt(u/M)[1],F('0.00000004')*u)
    check(len(bands)==190)
    raw=F('1.779700') if M==M0 else length-err
    print('pool',M,'width',dn(length),'error',up(err),'removed',up(cost),'usable',dn(raw-cost))
    return raw-cost,bands
def old(M,z,idx,k,d,c,rec,seq,zero):
    l=3*lo(F(4,3));L=hi(2*M);e=L/M
    def collision(i,f):
        return i*lo(2)/700+f*lo(6)+(3+F(5,M))*lo(4*z/3)-12*e
    A=collision(idx,F(1,4)-F(1,M))
    B=collision(336,F(1,4)-F(1,M))
    C=collision(336,k)
    print('old',M,'edge',dn(A),'end',dn(B),'early',dn(C))
    check(A>0 and B>F('.01209') and C>0)
    pp=336*lo(2)/700-12*e-c
    check(pp-hi(4)/M>F('.00268') and pp+l-hi(2)/M>F('.86573'))
    check(lo(2)/700>2*e)
    # all p>sqrt(2M), p>=5 have multiplicity <=1
    eta=(rt(F(2*M))[1]+2)*e+F('.00201')*hi(2)+F('.00002')*hi(3)
    print('eta',up(eta));check(eta<F('.006'))
    for v,q in [(rec,F(1)),(seq,F(2)),(zero,F(2,3))]:
        a=F('.006')+v*hi(2*q)-l
        b=F('.012')+v*hi(4*q)-2*l
        g=d+v*hi(24*q)-2*l
        print('k/M',v,'factor',q,'decay',dn(-max(a,b,g)))
        check(max(a,b,g)<-F('.00004') and M>10**7)
def density():
    M=M0;L=hi(2*M)
    a=3*lo(F(4,3))
    check(a-hi(24*M)/M>F('.863045'))
    check(F('.000091')*M>L)
    check((F(1,4)-F(1,M))*lo(6)+F('.000685')>F('.448624'))
    check(F('1.776589997')-F('.448624')<F('1.327966')<-3*hi(F('.642')))
    e=(12*L+1)*L/M
    check(e<F('.000091') and F(5,4)**24>192 and M>96*1423)
    err=max(F('1.95')*rt(F(2,M))[1],F('0.00000008'))
    bound=48*e+F(10,12)+24*err
    print('reserve',up(e),'obstruction',up(bound));check(bound<F('.848'))
    for v,t in [('.25','.415015'),('.48162','.000008')]:
        b=a-hi(F(5,2))/M-F(v)*hi(6)-F('.000091')
        check(b>F(t));print('common prefix',v,dn(b))
    check(F('.00059')*M/L>1441)
    check(F('.00059')+F('.000091')<F('.000685'))
if __name__=='__main__':
    old(M0,F('.5805'),324,*map(F,('.24326','1.522876','.330015','.0639','.05248','.07328')))
    old(M1,F('.58065'),323,*map(F,('.24282','1.513971','.325560','.0667','.05478','.07649')))
    density()
    w0,b0=pool(M0);w1,b1=pool(CUT)
    check(b0==b1)
    for M,w in [(M0,w0),(CUT,w1)]:
        c=real(M)
        check(c<F('1.776589997'))
        print('log margin',dn(w-c));check(w-c>F('.000685'))
    Path('bands114.txt').write_text(''.join('%d %d %d %d\n'%t for t in b0),encoding='ascii')
    print('F114 BOUNDS PASS (requires separate finite sieve)')
