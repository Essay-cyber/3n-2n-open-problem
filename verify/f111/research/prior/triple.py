"""Rational poles, direct polynomial reduction and primitive height."""
from height import F,prod,comb,mul,add,lcm,gcd,flog,check,v
poles=(135,189,2601,153)
primes=(2,3,5,7,17)
def den(C,a,b,d):
    x=F(C,9);s=x.numerator;t=x.denominator;A=8*(s-t)
    W=lcm((s-9*t)**2//gcd(s,9),A)
    return (9*s)**a*9**d*(s-9*t)*A**(b+1)*W**d
def hpoly(C,a,b,d):
    c=F(C,9);u=c+9;A=8*(c-1)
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
    check(all(F(v).denominator==1 for v in poly))
    return N,list(map(int,poly)),t
def one(c,a,b,d):
    N=a+b+d+2; L=lcm(*range(1,N+1))
    B,[h0,h1,h2],_=hpoly(c,a,b,d)
    g=c.numerator;h=c.denominator
    Lp=h**N;h0*=Lp;h1*=Lp;h2*=Lp;B*=Lp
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
            acc=g*(acc//h)-z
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
                t=g*(t//h)+((X*Y)**i)*w[i]*Lp
                M+=s[i]*w[i]*t*Y**(N-i)*(9//Y)**N
        check(M%Lp==0)
        out[pos]=F(out[pos]*y[N]+M//Lp,y[N]*L*L*B)
    return out

def triple(k=21):
    return (9*F((k*k-9)**2,4*k*(k-1)*(k-9)), 9*F(k*(k*k-9),3*k*k-20*k+9),F(9*k))
def build(cs,eps,a,b,d):
    for j in [9,81]:
        check(prod((1-F(j,c))**e for c,e in zip(cs,eps))==1)
    raw=[one(c,a,b,d) for c in cs]
    return [-sum(e*x for e,x in zip(eps,row)) for row in zip(*raw)]
def height(vec,n):
    E=lcm(*(t.denominator for t in vec))
    h=gcd(*(int(t*E) for t in vec))
    P,Q,R=[int(t*E)//h for t in vec]
    A,B,C=4**n*R,2*6**n*(Q-R),9**n*(P-2*Q+R)
    g=gcd(A,B,C)
    check((36**n)%g==0)
    A,B,C=A//g,B//g,C//g
    det=4*A*C-B*B
    X=F(3,2)**n;L=F(3,4)**n
    points=[X,X+L]
    if A and X<F(-B,2*A)<X+L:points.append(F(-B,2*A))
    val=[A*z**2+B*z+C for z in points]
    norm=max(map(abs,val))
    return [n,flog(E),h if h<10**10 else ('bits',h.bit_length()),P.bit_length(),Q.bit_length(),R.bit_length(),int(det>0 and A>0),int(norm==val[1]),v(g,2),v(g,3),flog(norm)]
def run(cs,eps,b,M,show=True):
    a=2*b-1;d=M-b;n=3*(M+1)
    u=build(cs,eps,a,b,d)
    H=height(u,n)
    if show:print(*H,flush=True)
    return H
if __name__=='__main__':
    print('triple',*triple())
    for b,M in ((35,74),(44,93),(70,148),(88,186),(105,222)):
        z=run(triple(),[1,-2,2],b,M)
        check(z[6:8]==[1,1])
    print('TRIPLE PASS')

