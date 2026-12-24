"""F115. Certified lower bounds with rational log enclosures. Python 3.10+."""
from analytic44 import log,check,F
M=44739275
def lo(x):return log(F(x))[0]
def hi(x):return log(F(x))[1]
def dn(x):return x*10**9//1
L,U=3*lo(F(4,3)),3*hi(F(4,3))
lp=hi(2*M)/M
reserve=F('.000091')
check((12*hi(2*M)+1)*lp<reserve)
check(hi(2*M)>2 and lp<F('.00000041'))
check(hi(2)<L and reserve<F('.000685'))
check(hi(2)/L<1)
def bounds(name,a,b,r,h,core_min,q_min):
    a,b,r,h,core_min,q_min=map(F,(a,b,r,h,core_min,q_min))
    c=a+b;t=min(r,h)
    check(0<a<b and c<=F('.48162') and 0<=r<1 and 0<=h<1)
    # Early i <= aT, late bT-1 <= j <= (b+a)T. T>=M.
    # Constants 10/T cover all additive floor/log losses in each of rows 1--4.
    err=F(10,M)
    check(max(hi(8*4),hi(3*16*2),hi(32*F(5,2)*8*2),hi(2*4*2))<10)
    gap=((1+h)*b-(1-r)*a)*lo(2)-(r+h)*U-err
    unique=b*lo(3)-a*hi(2)-(r+h)*(U-b*lo(2))-err
    free=L-a*hi(6)-c*hi(2)-(r+h)*U+t*b*lo(2)-2*reserve-err
    need=t*(U-b*lo(2))
    room=L-c*hi(6)-reserve-need-lp-err
    core=L-c*hi(6)-reserve-hi(F(5,2))/M
    q=L-c*hi(2)-hi(F(5,2))/M
    check(min(gap,unique,free-need,room,core-core_min,q-q_min)>0)
    check(q>F('.529') and r<=F('.38') and h<=F('.60'))
    check(F(3,2)<2 and h<1)
    check(q*(1-r)*M>hi(30))
    print(name,*(dn(v) for v in (gap,unique,free-need,room,core,q)),M*a//1+1)
print('case gap uniqueness surplus room core q min_length (rates in 1e-9)')
bounds('A','.001','.4164','.2','.2','.11507','.57372')
bounds('B','.025','.3975','.18','.18','.10593','.57019')
bounds('C','.001','.48','.38','0','.00111','.52964')
bounds('D','.001','.48','0','.60','.00111','.52964')
# Persistence using B. q at later steps grows by 3^d, and the determinant
# in the earlier coordinates requires a factor 2^d on the denominator.
check(F('.02')*F('.57019')>F('.01')*(hi(2)+F('.16')*hi(3)))
check(F('.01')*hi(6)-F('.84')*F('.57019')<-F('.45'))
check(hi(100)/M<F('.001'))
# Model in section 12. Only terms decreasing with M are evaluated at M0.
y=hi(8)/M+2*hi(3)**2/lo(F(M,96))
gap=3*lo(F(3,2))-F('.95')*hi(2)-F('.5')*hi(3)-hi(12)/M
pool=F('1.77625')-(3+F(5,M))*hi(F(4,3))-hi(2)/M
check(y<F('.19') and gap>0 and pool>F('.913'))
check(F(5,3)+hi(2)/L<3 and F('.481')*(1+F(3,M))+F(1,M)<F('.5'))
print('model log margins:',dn(F('.19')-y),dn(gap),dn(pool-F('.913')))
print('F115 BOUNDS PASS')
