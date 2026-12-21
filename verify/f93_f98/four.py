"""Exact arithmetic for the four-pole construction at the 9 endpoint."""
from height import F,prod,comb,mul,add,lcm,gcd,flog,check,v
poles=(135,189,2601,153)
primes=(2,3,5,7,17)
def den(C,a,b,d):
    c=C//9;A=8*(c-1)
    W=lcm((c-9)**2//gcd(c,9),A)
    return C**a*9**d*(c-9)*A**(b+1)*W**d
def hpoly(C,a,b,d):
    c=C//9;u=c+9;A=8*(c-1)
    W=[(c-9)**2,-2*u,1];B=[A,1]
    P=mul(W,B);Q=add(mul([u,-1],B),mul([-b-1],W))
    t=[F(1)]
    for k in range(d):
        num=sum((Q[j]-(k-j)*P[j+1])*t[k-j] for j in range(min(2,k)+1))
        t.append(num/((k+1)*P[0]))
    N=den(C,a,b,d)
    factor=F(-N,C**a*9**d*(c-9)*A**(b+1))
    z=[0,0,0]
    E=add(mul([u,-1],B),mul([-b-1],W))
    D=mul(W,[-A,-1])
    for i in range(d+1):
        h=t[i]*factor
        check(h.denominator==1)
        for j in range(3):
            if 0<=d+j-i<=2:z[j]+=h.numerator*E[d+j-i]
            if 0<=d+j-i+1<=3:z[j]+=h.numerator*i*D[d+j-i+1]
    poly=[z[0]+u*z[1]+u*u*z[2],-z[1]-2*u*z[2],z[2]]
    check(z[2]==-(b+d+2)*factor*t[d])
    return N,poly,t
def one(c,a,b,d):
    N=a+b+d+2; L=lcm(*range(1,N+1))
    B,[h0,h1,h2],_=hpoly(c,a,b,d)
    f=mul([comb(b,i)*(-1)**i for i in range(b+1)],
          [comb(d,i)*9**(d-i)*(-1)**i for i in range(d+1)])
    f=[0]*a+f+[0,0,0,0]
    w=[0]+[L//i for i in range(1,N+1)]
    y=[9**i for i in range(N+1)]
    s=[0]*(N+1)
    # symmetric coefficient table. For each diagonal j-i, accumulate (C-uv) quotient.
    out=[0]*3
    for j in range(N,-1,-1):
        acc=0
        for i in range(N-j,-1,-1):
            if i<a and acc==0:break
            k=i+j
            z=h0*f[i]*f[k]+h1*(f[i-1]*f[k]+f[i]*f[k-1])
            z+=h2*(f[i-2]*f[k]+2*f[i-1]*f[k-1]+f[i]*f[k-2])
            acc=c*acc-z
            if i:
                mult=2 if j else 1
                t=acc*w[i]*w[k]
                out[0]+=mult*t;out[1]+=t*((y[i]+y[k]) if j else y[i])
                out[2]+=mult*t*y[i+k] if i+k<=N else mult*t*y[i]*y[k]
        s[j]=-acc
    check(s[0]==0)
    for pos,(u,vv) in enumerate(((1,1),(1,9),(9,9))):
        M=0
        for X,Y in [(u,vv),(vv,u)]:
            t=0
            for i in range(1,N+1):
                t=c*t+((X*Y)**i)*w[i]
                M+=s[i]*w[i]*t*Y**(N-i)*(9//Y)**N
        out[pos]=F(out[pos]*y[N]+M,y[N]*L*L*B)
    return out
def run(a,b,d,n,poles=poles):
    M=b+d; A=a+d+1; m=M+1
    N=a+b+d+2; L=lcm(*range(1,N+1))
    D=lcm(*(den(c,a,b,d) for c in poles)); E=L**2*D
    check(D==2**(8*m+3)*3**(2*a+2*d+2*m)*5**(2*d+1)*7**(2*d+1)*17**(2*a))
    raw=[one(c,a,b,d) for c in poles]
    vec=[2*t[3]-sum(t[:3]) for t in zip(*raw)]
    check(all((t*E).denominator==1 for t in vec))
    P,Q,R=[int(t*E) for t in vec]
    check(P>0 and R>0 and P*R>Q**2)
    check((P-2*Q+R)%2**(6*m-3)==0 and (R-Q)%2**(3*m)==0)
    check(R%3**(4*A-5)==0 and Q%3**(2*A-3)==0)
    H=gcd(P,Q,R)
    x=F(3,2)**n;u=F(3,4)**n
    G=gcd(4**n*R,2*6**n*(Q-R),9**n*(P-2*Q+R))
    base=2**min(2*n,n+1+3*m,6*m-3)*3**min(4*A-5,n+2*A-3,2*n)
    check(G%base==0 and G%H==0 and (36**n)%(G//H)==0)
    q=G//H
    pol=[4**n*R//G,2*6**n*(Q-R)//G,9**n*(P-2*Q+R)//G]
    check(gcd(*pol)==1)
    Y=F(9**n*max(4**n*P,4**n*P+2**(n+1)*Q+R),4**n*G)
    check(Y==max(pol[0]*z*z+pol[1]*z+pol[2] for z in (x,x+u)))
    # J_0 is the exact raw common-denominator test threshold for K=G/base.
    J0=Y*(G//base)
    E0=lcm(*(t.denominator for t in vec))
    hc=H*E0//E
    check(hc*E==H*E0)
    check(R>2**(n+1)*abs(Q))
    print('row',len(poles),n,a,b,d,'log2floor D E E0 hc H',flog(D),flog(E),flog(E0),flog(hc),flog(H),
          'v2 v3',v(q,2),v(q,3),'raw P Q R',*(flog(abs(t)) for t in vec),
          'K threshold norm',flog(G//base),flog(J0),flog(Y))
    if n==282:
        for prime in primes:
            print('prime',prime,'vD',v(D,prime),'vE0',v(E0,prime),'vH',v(H,prime))
    print('factored',n,'exponents',*[v(E0,p) if E0%p==0 else 0 for p in primes],
          'remaining numerator', hc if hc.bit_length()<44 else hc.bit_length())
    return vec
if __name__=='__main__':
    for b,M in ((35,74),(44,93),(70,148),(88,186),(105,222)):
        for fam in (poles,):
            run(2*b-1,b,M-b,3*(M+1),fam)
    print('HEIGHT PASS')
