"""F127. Integer examples and direct continued fraction tests; Python 3.10+.
No large-index sieve is attempted."""
from carry126 import *
from math import ceil
def below(x):return (x.numerator-1)//x.denominator
def v2(x):
    check(x>0)
    return (x&-x).bit_length()-1
def next_digit(X,U,h):
    # Usual simple CF recurrence, canonical last digit.
    c=gcd(U,h)
    a,b=X.numerator,X.denominator*h
    P,Q,p,q=0,1,1,0
    while b:
        k,t=divmod(a,b)
        P,Q,p,q=p,q,k*p+P,k*q+Q
        if q>h:
            check((P,Q)==(U//c,h//c))
            return k
        a,b=b,t
    raise ValueError("no next digit")
def ranges(n,keep):
    lower=min(keep)
    N,d,a,b,z=data(n)
    P0=band_sum(N,d+1,N)[0]*8
    W=C=comb(N,d);table={d:(W,C)}
    for j in range(d-1,lower-1,-1):
        C,r=divmod(C*(j+1),N-j)
        check(not r)
        W=8*W+C
        if j in keep:table[j]=(W,C)
    return (P0,table)
def inputs(n,ms):
    N,d,a,b,z=data(n);mb=d-31*n//125-(n+1999)//2000
    P0,S=ranges(n,set(ms)|{mb})
    T={m:F(a*S[m][0],8**(d-m)) for m in S}
    Td=T[mb];U=Td//1+1
    x=F(3,2)**n;L=F(3,4)**n
    Rb=b*x-a*P0-Td
    check(0<Rb<L)
    return P0,S,T,Td,U,x,L,Rb
def test_model(n,wide=False):
    N,d,a,b,z=data(n)
    ms=cuts(n)
    if not ms:return 'unaligned'
    if wide:ms=[ms[0]-i*z for i in range(4)]
    mi,ma=min(ms),max(ms)
    P0,S,T,Td,U,x,L,Rb=inputs(n,ms)
    if (U+a*P0)%b:return 'mod3'
    Y=(U+a*P0)//b
    A=(Y<<n)-3**n
    ps=primes(N);pool=[p for p in ps if N-mi<p];P=prod(pool)
    if gcd(U,P)!=1:return 'matched'
    hs=balance(pool)
    D=forced(N,ma,ps)
    check(D%P==0)
    Delta=F(1,2**((87*n+999)//1000))
    eps=U-Td
    # Actual conditional digits must be constant throughout this open window.
    predicted={}
    for m in ms:
        r=Td-T[m]
        if r<=0 or 2*max(hs)*(r+Delta)>=1:return 'size'
        for h in hs:
            left=endfloor(U,h,1/(r+Delta));right=endfloor(U,h,1/r)
            if left!=right:return 'jump'
            predicted[m,h]=left
    if Delta<=14*L:return 'width'
    j=18*n//100;w=8*n//100
    if not ma<j<d:return 'size'
    D*=3**w
    M=8**j*D;step=F(b*M,1<<n)
    kl=(eps-Delta)//step+1;ku=below((eps-Delta/2)/step)
    if ku-kl<3:return 'mesh'
    # Preserve actual W mod P and all interval gcds. Two perturbed instances.
    V=((n//3-1)+1)//2
    for k in (kl,ku):
        F1=3**n+M*k;A1=(Y<<n)-F1
        check(k!=0 and comb(N,j)+b*D*k>0)
        check(F1>0 and (F1-3**n)%(8**j*P*3**w)==0)
        check(A1>0 and F(A1,1<<n)>Delta/7>L)
        check(Delta/2<U-Td-k*step<Delta)
        # Lift the high integer part to recover the longer ternary congruence.
        g=( -(F1-3**n)*pow(8**(d+1)*P,-1,3**V))%(3**V) or 3**V
        F2=F1+8**(d+1)*P*g
        check((F2-3**n)%(8**j*P*3**V)==0)
        check(((Y+8*a*P*g)<<n)-F2==A1)
        for m in ms:
            Q=8**(d-m)
            W,C=S[m]
            W1=W+b*D*k*8**(j-m)
            E=Q*U-a*W1
            check(W1%P==0 and gcd(E,P)==1 and v2(E)==v2(a*C))
            check(F(a*W1,Q)==T[m]+k*step)
            check(F(E,Q)==Td-T[m]+Rb+F(b*A1,1<<n))
            for h in hs:
                check(next_digit(F(a*W1,Q),U,h)==predicted[m,h])
    # Fixed small-error models preserve only prescribed primes of P.
    jp=ma+z;R=1
    for p in pool:
        if (R*p).bit_length()<=n//20:R*=p
    mod=8**jp*R
    lo=ceil(x/2);hi=3*x//4
    Ap=lo+(A-lo)%mod
    while Ap<=hi:
        k=(A-Ap)//8**jp
        if Ap!=A and all((A-Ap)%p!=0 and (U*2**n-b*(A-Ap))%p!=0 for p in pool if R%p):break
        Ap+=mod
    if Ap>hi:return 'small mesh'
    for m in ms:
        W,C=S[m];Q=8**(d-m)
        Wp=W+b*k*8**(jp-m)
        Ep=Q*U-a*Wp
        check(comb(N,jp)+b*k>0 and gcd(Ep,P)==1 and Wp%R==0)
        check(v2(Ep)==v2(a*C) and F(Ep,Q)==Td-T[m]+Rb+F(b*Ap,1<<n))
        for h in hs:
            check(next_digit(F(a*Wp,Q),U,h)==predicted[m,h])
    return (len(ms),len(pool),(ku-kl+1).bit_length(),R.bit_length(),18*len(ms))
if __name__=='__main__':
    from collections import Counter
    sizes=[1920,2304,2688,3072,3840,4608,5376,6144,6912,7680,8448,9216,10752,12288,15360,18432]
    for wide in (False,True):
        print('extended small sample cuts' if wide else 'F126 aligned sample cuts')
        c=Counter();tot=0
        for n in sizes:
            row=test_model(n,wide)
            if isinstance(row,str):c[row]+=1;print(n,row,flush=True)
            else:
                print(n,*row,flush=True);tot+=row[-1];c['ok']+=1
        print('samples',dict(c),'CF checks in completed samples',tot)
    print('F127 models PASS')
