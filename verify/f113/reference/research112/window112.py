"""Exact type-I windows for a fixed integral matrix. No approximation to logs."""
from math import gcd
from fractions import Fraction as F

def two(x,p):
    if not x:raise ValueError('zero column')
    j=0
    while x%p==0:
        j+=1
        x//=p
    return j

def fixed_data(V,Y):
    (a,b),(c,d)=V
    D=abs(a*d-b*c)
    if not D or gcd(a,b,c,d)!=1 or Y%3==0:raise ValueError('primitive V, nonzero determinant and 3-unit Y required')
    H=gcd(a*Y+b,c*Y+d)
    return H,D//H,two(gcd(a,c),2),two(gcd(b,d),3)

def weight(data,k):
    H,g,A,B=data
    z=2**min(k,A)*3**min(k,B)
    if g%z:raise ArithmeticError('content does not divide complementary factor')
    h=6**k*H//z
    return h*gcd(2,h,g//z)

def windows(V,Y,first,last,threshold=F(1,2)):
    """All k in the supplied index range with rho>=threshold, assuming Y inside I."""
    if first<1 or last<first or threshold<=0:raise ValueError('range')
    x=fixed_data(V,Y)
    A=x[2]
    def ok(i):
        return weight(x,i)*threshold.denominator>=threshold.numerator*9**i
    out=[]
    for l,r in [(first,min(last,A)),(max(first,A+1),last)]:
        if l>r or not ok(l):continue
        a,b=l,r+1
        while a+1<b:
            m=(a+b)//2
            if ok(m):a=m
            else:b=m
        if out and out[-1][1]==l-1:out[-1]=(out[-1][0],a)
        else:out.append((l,a))
    return out

if __name__=='__main__':
    count=0
    for Y in (1,2,4,5,8,40,64,121):
        for a in range(6):
            for b in range(4):
                for t in (1,2,4,7,11,13,19,25):
                    V=[[2**a,3**b*t-2**a*Y],[0,2*3**b*t]]
                    if gcd(*V[0],*V[1])!=1:continue
                    for threshold in [F(1,2),F(1)]:
                        W=windows(V,Y,1,18,threshold)
                        brute=[]
                        for k in range(1,19):
                            rows=[[i*3**k,j*2**k] for i,j in V]
                            m=gcd(*rows[0],*rows[1])
                            D=abs(rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0])//m**2
                            h=gcd(*(i*2**k*Y+j*3**k for i,j in rows))//m
                            if F(h*gcd(2,h,D//h),9**k)>=threshold:brute.append(k)
                        if brute!=[k for x,y in W for k in range(x,y+1)]:raise ValueError('window')
                        count+=1
    print('exact window comparisons',count)
    print('example',windows([[8,11-8*40],[0,22]],40,1,18))
    print('F112 WINDOWS PASS')
