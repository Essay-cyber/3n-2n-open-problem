"""F124 direct beta-integral and local-line checks. No large-n scans."""
from local124 import primes,direction,members,det,dot,require,lattice,norm,primitive,reduce2
from fractions import Fraction as F
from math import comb,gcd
def integrals(J,B,D,i):
    N=J+B+D
    t=comb(B+D,D);I=t
    for k in range(D):
        t,z=divmod(8*t*(N+i-k)*(D-k),(k+1)*(B+D-k))
        require(z==0);I+=t
    l=J-1+i
    t=comb(l+D,D);Q=t
    for k in range(l):
        t,z=divmod(9*t*(l-k)*(B+k+1),(l+D-k)*(k+1))
        require(z==0);Q+=t
    C=(-8)**(B+D+1)*((-1)**D)*Q
    require((I-C)%9**(J+D+i)==0)
    return I,C
def double(n,ps):
    J,B,D=(a*n//18 for a in (5,2,4));N=J+B+D
    G=1
    for p in ps:
        if p>N:break
        a=p
        while a<=N:
            if N//a-J//a-B//a-D//a==2:G*=p
            a*=p
    return G
def sample(n):
    J,B,D=(a*n//18 for a in (5,2,4));N=J+B+D
    k=3*(B+D+1);h=min(n,2*(J+D))
    ps=primes(N+2);G=double(n,ps)
    dat=[integrals(J,B,D,i) for i in [0,1]]
    A=tuple(I-C for I,C in dat)
    require(abs(dat[0][0]*dat[1][1]-dat[0][1]*dat[1][0])==
            9**(J+D)*8**(B+D+1)*comb(N,B)*comb(J+D,D))
    den=(1<<(2*n))*G
    E=sum(((1<<max(n-k,0))*3**(n-h)*(((1<<n)+1)*I+abs(C)))**2 for I,C in dat)
    out=[];v=[];cnt=0;vertical=0;alllines=[]
    for i in range(2):
        lines=[(p,direction(n,p,t)) for p,t in members(n,ps,i)]
        alllines.extend(lines)
        for p,u in lines:
            require(det(A,u)%p==0 and (A[0]%p or A[1]%p))
            cnt+=1;vertical+=int(u[0]==0)
        M,z,w=lattice(lines);v.append(z)
        require(M>1)
        short=norm(z)*den**2>E
        out.append((M.bit_length(),norm(z).bit_length(),int(short)))
        # planted vector: precisely the first prime has the wrong direction.
        a=lines[0][0]
        data=[(p,(1,0) if p==a else (13,20)) for p,u in lines]
        mod,t,_=lattice(data)
        require(mod==M and M>569*a*a and t==(13*a,20*a))
    parallel=det(*v)==0
    # If the exact area bound is too weak, do not infer exclusion from this test.
    _,z,_=lattice(alllines)
    combined=norm(z)*den**2>E
    print(n,cnt,vertical,*out,'combined',int(combined),'parallel',parallel,'bound bits',((E+den**2-1)//den**2).bit_length())
    return cnt,vertical,any(r[2] for r in out),parallel,combined
def toy():
    count=0
    for a in range(2,31):
        for r in range(a):
            v,w=reduce2((1,r),(0,a))
            best=min(x*x+y*y for x in range(-a,a+1) for y in range(-a,a+1)
                     if (x or y) and (x*r-y)%a==0)
            require(norm(v)==best);count+=1
    print('small brute minima',count)
def center_tests():
    # Verify the marked interval on either side for exact rational perturbations.
    cases=0
    for n in range(450,630):
        J,B,D=(t*n//18 for t in (5,2,4))
        I,C=integrals(J,B,D,0);K,L=integrals(J,B,D,1)
        R=F(K,I);S=F(L,C);t=F(C,I)
        x=F(3,2)**n
        U=(K-L)*F(1,I-C)
        a=(R-1)/(S-1) if t>0 else (2-R)/(S-2)
        threshold=x*a/(abs(t)-a)
        require(1<R<2 and 12<U<13 and threshold>0)
        for c in [F(1,2),F(99,100),F(101,100),F(2)]:
            delta=threshold*c
            w=t*delta/(x+delta)
            la=(R-w*S)/(1-w)
            require((1<la<2)==(c<1))
            cases+=1
    print('exact rational mark tests',cases)
if __name__=='__main__':
    toy();center_tests()
    print('n primes vertical (bits M1,bits min^2,exact exclusion) (same M2) parallel bound bits')
    T=[sample(n) for n in [1800,2700,3600,4500,5400,6300,7200,8100,9000,9900,10000,10800,11700,12600,13500,14400]]
    print('directions, vertical, excluded, parallel, joint exclusion',*(sum(a) for a in zip(*T)))
    print('planted tests',2*len(T))
    print('exact integer tests PASS')
