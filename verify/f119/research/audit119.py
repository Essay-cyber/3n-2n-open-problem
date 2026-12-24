from fractions import Fraction as F
from math import comb,gcd,lcm
from phase119 import check
from prime119 import lossbits
import itertools
def integral(j,b,d,s):
    return sum(F((-1)**(i+k)*9**(d-k)*comb(b,i)*comb(d,k)*s**(j+i+k+1),j+i+k+1) for i in range(b+1) for k in range(d+1))
def costs(n):
    check(n)
    n=abs(n)
    for i in range(2,193):
        while n%i==0:n//=i
    return n.bit_length() if n>1 else 0
checks=0
for j in range(13):
    for b in range(9):
        for d in range(min(j,8)+1):
            h=j+b+d+1
            A=integral(j,b,d,9);B=integral(j,b,d,1)
            m=lcm(*range(1,h+1))
            check(costs(int(A*m))+costs(int(B*m))+costs(int((A-B)*m))==lossbits(j,b,d))
            Z=sum((-9)**i*comb(j+i,i)*comb(h,b-i) for i in range(b+1))
            check(A==F(9**(j+d+1)*Z,comb(h,b)*comb(h-b-1,j)*(h-b)))
            checks+=1
print('low-degree identities',checks)
cnt=0
for ei,ej,d in itertools.product(range(14),repeat=3):
    qi=35*3**ei;qj=55*3**ej;f=3**min(ei,d+ej)
    check((3**d*17*qj-2**d*13*qi)%f==0)
    check(qi*qj//f<=max(qi*55,qj*35))
    cnt+=1
print('mixed denominator cancellations',cnt)
cnt=0
for Y in range(1,250):
    if Y%3==0:continue
    for h in range(1,31):
        yy=F(2**h*Y,3**h)
        check(yy.denominator==3**h)
        v=yy.numerator%yy.denominator
        check(0<v<3**h and (2**(h+1)*Y%3**(h+1)-2*v)%3**h==0)
        for z in (F(1,3),F(1),F(3,2),F(19,10)):
            # synthetic real centre, not a power or claimed failure
            L=F(3,4)**(100-h);x=yy-L*z/2**h
            check(0<yy-x<L and yy//1==x//1)
            check(((yy-x)*2**h<L)==(z<1))
            cnt+=1
print('synthetic phase comparisons',cnt)
cnt=0
for k in range(21):
    for delta in (F(1,2*6**k*11),F(9,20*6**k*11)):
        W=11;check(F(2,5)<6**k*W*delta<=F(1,2))
        for j in (k,k+1):
            q=3**j*W
            check(q*delta*2**j<=(F(1,2) if j==k else 3))
            if j==k+1:check(q*delta*2**j>F(3,2))
            cnt+=1
print('two-step scaling',cnt)
print('F119 AUDIT PASS')
