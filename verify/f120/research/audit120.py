"""Independent small checks. The synthetic tuples are not counterexamples."""
from math120 import *
from math import comb, gcd, prod
from orbit120 import E,prime
from cross120 import AB
from random import Random
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
def raw(n,i):
    b=443*n//1000;d=557*n//1000
    return sum((-9)**j*comb(n-1+i+j,j)*comb(n+b+d+i,b-j) for j in range(b+1))
def directmod(n,i,p):
    b=443*n//1000;d=557*n//1000
    def binom(x,y):
        a=1
        while y and a:
            a=a*comb(x%p,y%p)%p
            x//=p;y//=p
        return a
    return sum(pow(-9,j,p)*binom(n-1+i+j,j)*binom(n+b+d+i,b-j) for j in range(b+1))%p
count=0
for p in [7,11,13,17,23,31,47,149,151]:
    for s in [1,2,6,7,11,33,44,67,100,443,1000,1023]:
        for i in range(2):
            v=E(p,s,i)
            check(v==raw(s,i)%p)
            q=p**(2 if s<8 and p<50 else 1)
            r=(443*s*q//1000)%q
            k=directmod(q*s,i,p)
            check(k==v*pow(-9 if i else -1,r,p)%p)
            count+=1
print('Lucas and block identities',count)
rr=Random(20261222)
for _ in range(800):
    n=rr.randrange(1,520);i=rr.randrange(2)
    p=rr.choice([5,7,11,13,19,43,71,137,293])
    check(E(p,n,i)==raw(n,i)%p)
print('raw integral coefficient tests',800)
# direct integration by expanding the two polynomials, independent of recurrence
cnt=0
for j in range(7):
    for b in range(6):
        for d in range(j+1):
            def integral(x):
                return sum(F(comb(b,k)*comb(d,l)*9**(d-l)*(-1)**(k+l)*x**(j+k+l+1),j+k+l+1) for k in range(b+1) for l in range(d+1))
            A,B=AB((j,b,d))
            check(A*integral(1)==B*integral(9))
            cnt+=1
print('label tests',cnt)
for _ in range(10000):
    a=rr.randrange(1,10000);b=rr.randrange(1,700)
    q=F(a,b)
    i=rr.randrange(1,41);s=rr.randrange(1,31)
    z=q*F(3,2)**s
    if z.denominator%2:check(q.numerator%2**s==0)
    check((z-F(3,2)**(i+s))/F(3,4)**(i+s)==(q-F(3,2)**i)/F(3,4)**i*2**s)
print('rational transports',10000)
# F119 supplied archive integrity and minimum of scanned windows
with ZipFile(Path(__file__).resolve().parents[1]/'reference/ATG_F119_v35.zip') as f:
    for row in f.read('SHA256SUMS.txt').decode().splitlines():
        val,path=row.split('  ',1);check(sha256(f.read(path)).hexdigest()==val)
    rows=f.read('research/window119.log').decode().splitlines()
    check(len(rows)==32)
    distances=[]
    for i,row in enumerate(rows):
        t=row.split()
        a,b,g,l,m,h,x,k=map(int,t[:-1])
        check(t[-1]=='PASS' and a==100+i*2**26 and b==a+2**26-1 and a<=k<=b and h==0 and m==2**26)
        distances.append(x)
    check(min(distances)==5528886 and b+1==H and min(distances)-2048>2048)
    print('old logs',len(rows),min(distances),b)
print('F120 AUDIT PASS')
