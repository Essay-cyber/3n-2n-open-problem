"""F119. Directed bounds for two tagged integral matrices and the original grid."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,comb,lcm
def check(v):
    if not v: raise ArithmeticError("bound failed")
def up(x,bits=64):
    return F(-((-x.numerator*(1<<bits))//x.denominator),1<<bits)
def low(x,bits=64):
    return -up(-x,bits)
def rt(x):
    t=isqrt((x.numerator<<128)//x.denominator)
    return F(t,2**64),F(t+1,2**64)

def log1(x):
    check(1<=x<=2)
    t=(x-1)/(x+1); v=t
    s=F(0)
    for i in range(26):
        s+=2*v/(2*i+1)
        v*=t*t
    return low(s),up(s+2*v/(53*(1-t*t)))
L2,U2=log1(F(2))
@lru_cache(None)
def log(x):
    x=F(x)
    check(x>0)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    a=x/(F(2)**k)
    if a<1:k-=1;a*=2
    a,b=log1(a)
    return a+min(k*L2,k*U2),b+max(k*L2,k*U2)



def lo(x):return log(x)[0]
def hi(x):return log(x)[1]
def floor(x):return x.numerator//x.denominator
def down(x):return floor(x*10**9)
def up9(x):return -down(-x)
def margin(label,x):
    print(label,down(x))
    check(x>0)
M=715827915
H=2**31+100
ell=3*lo(F(4,3));ellu=3*hi(F(4,3));L3=lo(3);U3=hi(3);L6=lo(6);U6=hi(6)
def err(x,m):
    return max(F('1.95')*rt(x/m)[1],F('.00000004')*x)
def double(y,m,base):
    # G uses the ORIGINAL band endpoints with base 300000000 in the old grid.
    R=sum(y);g=0;num=0
    for k in range(2,3201):
        t=[floor(v*k/R) for v in y]
        if sum(t)!=k-2:continue
        u=(R-F(3,base))/k;l=max(a/(i+1) for a,i in zip(y,t))
        if l>=u:continue
        check(l>=R/(k+1) and m*l>1423)
        loss=sum(max(F('.94')*rt(x/m)[1],F('.00000002')*x) for x in [l,u])
        if u>l+loss:g+=u-l-loss;num+=1
    return g,num
@lru_cache(None)
def lossbits(j,u,v):
    h=j+u+v+1
    f=[0]*(u+v+1)
    # (1-t)^u (9-t)^v via logarithmic derivative
    f[0]=9**v
    for k in range(u+v):
        a=(10*k-9*u-v)*f[k]+(u+v-k+1)*(f[k-1] if k else 0)
        f[k+1],rem=divmod(a,9*(k+1));check(rem==0)
    L=lcm(*range(1,h+1))
    A=B=0
    for k,a in enumerate(f):
        e=k+j+1;w=a*(L//e)
        A+=w*9**e;B+=w
    def bits(n):
        n=abs(n);check(n>0)
        for p in range(2,193):
            while n%p==0:n//=p
        return n.bit_length() if n>1 else 0
    return sum(bits(a) for a in (A,B,A-B))
def tags(y,m,K):
    R=sum(y)
    cuts=sorted({x/i for x in (*y,R) for i in range(1,K+2) if x*(K+1)>=R*i})
    check(cuts[0]*m>1423 and cuts[0]**2*m>R+F(1,m) and cuts[0]>F(1,256))
    val=F(0);loss=0;count=0
    for l,u in zip(cuts,cuts[1:]):
        x=(l+u)/2;j,b,d=(v//x for v in y);h=R//x
        if h!=j+b+d+1:continue
        check(j>=d and 1<=h<=K)
        count+=1
        loss+=lossbits(j,b,d)
        val+=max(0,u-l-F(4,m)-err(u,m))
    return val-loss*U2/m,count,loss
def rates(y,m,base,K):
    y=tuple(F(i,1000) for i in y)
    j,b,d=y;R=sum(y)
    check(1<=j and 1<=b+d and 2*(j+d)>3+F(9,m))
    # signs of derivative at either end after rounding
    for J in (j-F(2,m),j):
        for B in (b-F(1,m),b):
            for D in (d-F(1,m),d):
                for t,sg in ((F(1,20),1),(F(19,20),-1)):
                    check(sg*(J/t-B/(1-t)-D/(9-t))>0)
                    check(sg*(8*J/(1+8*t)+B/t-D/(1-t))>0)
    v=10*j+9*b+d;w=9*j+8*b-R
    a,A=rt(v*v-36*j*R);c,C=rt(w*w+32*b*R)
    t,T=18*j/(v+A),18*j/(v+a);z,Z=(w+c)/(16*R),(w+C)/(16*R)
    E=R*hi(R)-sum(q*lo(q) for q in y)
    g,n=double(y,m,base)
    P,count,loss=tags(y,m,K)
    common=E-g+(100+5*hi(3*m))/m
    X=common+j*hi(T)+b*hi(1-t)+d*hi(9-t)-3*L2
    Q=common+j*hi(1+8*Z)+b*hi(Z)+d*hi(1-z)+3*(b+d)*U2-3*L3
    U=max(Q,X-3*lo(F(3,2)))+U2/m
    V=(2*(j+d)-3-F(9,m))*L3-hi(3*m)/m
    print('base',m,'K',K,'single bands',count,'bits',loss,'double bands',n)
    print('G,P lower, X,U upper, V lower',down(g),down(P),up9(X),up9(U),down(V))
    print('P-X, P-U lower',down(P-X),down(P-U))
    return P,X,U,V
def main():
    print('Bounds at scale 1e9. Lower margins rounded down.')
    check(M==H//3-1)
    margin('sigma',F('1.632')+(3+F(5,M))*lo('.5805'))
    L=hi(F('2.1')*M)
    small=F('.00001');L0=F('.0000001')
    margin('logprime',L0-L/M)
    margin('matching-reserve',small-(12*L+1)*L/M)
    check(F(5,4)**29>F('2.1')*256)
    margin('no matching',F('.9')-58*small-F('10.5')/12-29*err(F('2.1'),M))
    margin('prime-total',F('2.11')-F('2.1')-max(F('.94')*rt(F('2.1')/M)[1],F('2.1')/50000000))
    z=F('.52');w=1/rt(F(M))[0]
    margin('small orders',F('.1')-((z+6*w)*(z+12*w)/3+z*w)*U3)
    # Restore both j=k and j=k+1 in F118 with factor 3.
    margin('F118-corrected',F('.293761')-F('.18')*(F('1.632')+U3/M))
    margin('F118-first-tag',F('.8')-F(5,M)-err(F(2),M)-F('.7996'))
    margin('F118-v3',F('.114')*L3-(9*U3+2*hi(3*M))/M-F('.12524'))
    margin('F118-dyadic',F('.000001')-2*hi(3*M)/M)
    margin('F118-line',F('.7996')+F('.12524')-2*(F('.16')+F('.293761')+F('.000001'))-U2/M)
    margin('F118-v3-r',F('.12524')-F('.0144')*F('1.632')/ell-F('.0892')*U3)
    margin('F118-shift',F('.294')*L3-(9*U3+2*hi(3*M))/M-F('.293761')-F('.0292'))
    for y,params,goals in [
      ((1018,400,618),('1.1608','1.48','0','.3975','.025','.105932','.04450'),
          ('1.86917','.37091','1.84605','.29882','1.1838','.29350')),
      ((1038,431,607),('1.48','1.632','.025','.408','.015','.10485','.02650'),
          ('1.88788','.33751','1.95959','.31859','1.4082','.31775')),
      ((1038,431,607),('1.48','1.632','.025','.3975','.025','.105932','.04450'),
          ('1.88788','.33751','1.95959','.31859','1.4082','.31775'))]:
        print('lambda x1000',y)
        sl,su,a,b,s,c,eta=map(F,params)
        j=F(y[0],1000);rho=F('.18');e=F(100,M)
        P,X,U,V=rates(y,M,M,320)
        p,x,u,v,S,Q=map(F,goals)
        check(P>p and X<x and U<u and V>v)
        margin('S minimum',min(p-x,p-u+sl)-S-e)
        margin('S over Xk',min(p-x-su*(1-a*L6/ellu),p-u+sl*a*L6/ellu)-F('.002')-e)
        margin('cost',Q-(rho*(1-a*L2/ellu)+F('.0158')/ell)*su-e)
        margin('r nonzero',v-Q)
        margin('r zero',j-F('.72')-F(6,M)-err(2*j,M)-Q)
        check(j-F('.72')-F(6,M)-err(2*j,M)>j-F('.7202'))
        check(2*j+F('.72')<2*(j+F('.72')) and j+F('.72')<2*j)
        if a>0 and s==F('.025'):rho=F('.17') # change only the short-pair test
        B=b+s;vv=ellu-b*L2
        margin('G1',((1+rho)*b-(1-rho)*(a+s))*L2-2*rho*ellu-e)
        margin('G2',b*L3-s*U2-2*rho*vv-e)
        margin('G3',ell-(a+s)*U6-(B-a)*U2-rho*(ellu+vv)-4*small-F('.1')-c-e)
        margin('G4',c-rho*vv-e)
        margin('tail',ell-B*U6-c-small-L0-e)
        margin('first51',ell-b*U6-c-eta-small-L0-e)
        margin('pool',S-4*small-F('.1')-c*su/ell-e)
        margin('high orders',S-F('.1')-2*small-F('1.06217'))
        margin('cover22',(c+22*(eta-L0))*sl/ellu-F('1.06217'))
        margin('cover51',50*(eta-L0)*sl/ellu-F('2.11'))
        margin('window min q',ell-B*U2-F('.569')-e)
        steps=1+floor(s*sl*M/ellu)
        print('minimum count',steps)
        check(steps==(24069773 if a==0 else (30688546 if s==F('.025') else 18413128)))
        check(eta>2*small and F('.002')>su*small/ell)
    print('F119 MATRICES PASS')
if __name__=='__main__':main()
