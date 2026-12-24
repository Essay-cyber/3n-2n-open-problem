"""All inequalities and continued fractions use integer arithmetic."""
from math import comb
def digits(p,q):
    while q:
        d,p=divmod(p,q)
        yield d
        p,q=q,p

def check(n):
    N,d=(n+1)//2,(n+2)//3
    a,b=1<<(3*d-n),3**(2*N-n)
    den,F=1<<n,3**n
    Y=F//den+1
    A=Y*den-F
    fail=(F-1)//(den-1)!=F//den
    assert fail==(A*den<F)
    C=[1]
    for j in range(N):
        C.append(C[-1]*(N-j)//(j+1))
    P=sum(C[j]<<(3*(j-d)) for j in range(d+1,N+1))
    lo,hi=9*n//100,11*n//100
    J=17*n//100
    start=(F+2*den-1)//(2*den)
    Ap=start+(A-start)%8**J
    assert 2*den*Ap>=F and 4*den*Ap<=3*F
    shift=(A-Ap)//8**J
    assert shift!=0 and C[J]+b*shift>0
    Cp=C.copy()
    Cp[J]+=b*shift
    Y1=(3*F)//(2*den)+1
    h=2*Y1-3*Y
    A1=2*den*Y1-3*F
    assert A1==3*A+h*den and h in (-2,-1,0,1)
    B=sum(C[j]<<(3*j) for j in range(lo))
    W=sum(C[j]<<(3*(j-lo)) for j in range(lo,d+1))
    Wp=W+(b*shift<<(3*(J-lo)))
    assert b*F==B+W*8**lo+8**d*P
    assert sum(c<<(3*j) for j,c in enumerate(Cp))==b*(den*Y-Ap)
    B1=sum(comb((n+2)//2,j)<<(3*j) for j in range(lo))
    E=[]
    count=0
    for m in range(lo,J+3):
        V=8**m
        Q=8**(d-m)
        z=(-a*W-1)%Q+1
        zp=(-a*Wp-1)%Q+1
        U=(a*W+z)//Q
        if m<=hi:
            assert (B*den+b*F)*2<den**2
            hit=(U+a*P)%b==0 and 0<(den*z-Q*B)*den<b*F*Q
            assert hit==fail
            assert zp*V==a*(B+b*Ap)
            assert (a*Wp+zp)//Q==b*Y-a*P
            cf=digits(a*Wp,Q)
            first,one,dig=next(cf),next(cf),next(cf)
            assert first+1==b*Y-a*P and one==1 and dig+1==Q//zp
            assert 0<(den*zp-Q*B)*den<b*F*Q
            if n%2:
                assert B1+A1==B+b*A+den*h
            else:
                assert B1+3*A1==9*(B+b*A)-V*C[m-1]+3*den*h
            B1+=comb((n+2)//2,m)*V
            count+=1
        # Signed residual with a fixed upper integer; never wrap at J.
        E.append(Q*(b*Y-a*P)-a*Wp)
        if m>lo:
            assert 8*E[-1]-E[-2]==a*Cp[m-1]
        if m>=lo+2:
            i=m-2
            defect=8*(i+1)*E[-1]-(8*(N-i)+i+1)*E[-2]+(N-i)*E[-3]
            expect={J-1:a*J*b*shift,J:-a*(N-J)*b*shift}.get(i,0)
            assert defect==expect
        B+=V*C[m]
        W=(W-C[m])//8
        Wp=(Wp-Cp[m])//8
    return count,fail
s=[check(n) for n in range(200,2001)]
print('indices',len(s),'failures',sum(x[1] for x in s))
print('real checks',sum(x[0] for x in s),'modified CF checks',sum(x[0] for x in s))
print('nonzero recurrence defects',2*len(s))
print('local128 PASS')
