"""Block certificate and exact arithmetic checks for Waring_Quadratic_Transfer.
Python 3.9+; no packages. Only the scalar and determinant checks are needed
to verify the certificate. Approximate row reductions only find witnesses.
"""
from fractions import Fraction as F
from random import Random


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def determinant(R):
    if len(R)==1:
        return R[0][0]
    if len(R)==2:
        return R[0][0]*R[1][1]-R[0][1]*R[1][0]
    if len(R)==3:
        (a,b,c),(d,e,f),(g,h,i)=R
        return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)
    return sum((-1)**i*x*determinant([r[:i]+r[i+1:] for r in R[1:]])
               for i,x in enumerate(R[0]))


def reduce_block(B, real):
    """Use Gram minors to size-reduce the truncated model.
    All operations on the full witness rows are unimodular.
    """
    k=1
    while k<len(B):
        G=[[dot(u,v) for v in B] for u in B]
        def minor(i,j,pre):
            return determinant([G[l][:pre]+[G[l][j]]
                                for l in list(range(pre))+[i]])
        for j in range(k-1,-1,-1):
            den=minor(j,j,j)
            num=minor(k,j,j)
            check(den>0,"singular approximation")
            t=(2*num+den)//(2*den)
            if t:
                for R in (B,real):
                    R[k]=[x-t*y for x,y in zip(R[k],R[j])]
                for i in range(k+1):
                    G[i][k]=G[k][i]=dot(B[k],B[i])
        if 4*minor(k,k,k-1)>=3*minor(k-1,k-1,k-1):
            k+=1
        else:
            for R in (B,real):
                R[k],R[k-1]=R[k-1],R[k]
            k=max(1,k-1)


def find_rows(X,Y,n,bits):
    D=1<<bits
    g=[(X**j*D)//(Y**j) for j in range(1,n+1)]
    rows=[[1]+g]+[[0]+[-D*int(j==i) for j in range(n)] for i in range(n)]
    for d in range(0,bits+60,60):
        shift=bits-min(d,bits)
        W=[[row[0]<<shift]+row[1:] for row in rows]
        cut=max(0,max(abs(a).bit_length() for row in W for a in row)-240)
        B=[[a>>cut for a in row] for row in W]
        reduce_block(B,rows)
    return [[row[0]]+[(row[0]*r-u)//D for r,u in zip(g,row[1:])]
            for row in rows]


def verify_rows(X,Y,n,rows,height,precision):
    check(len(rows)==n+1 and all(len(r)==n+1 for r in rows),"shape")
    check(abs(determinant(rows))==1,"independence")
    report=[]
    for row in rows:
        h=row[0]
        check(abs(h)<1<<height,"denominator")
        data=[abs(h).bit_length()]
        for j in range(1,n+1):
            delta=abs(h*X**j-row[j]*Y**j)
            check(delta<<precision < Y**j,"dual error")
            data.append(delta.bit_length())
        report.append(data)
    return report


def center():
    N=30600
    Y=1<<(2*N-2)
    X=pow(9,N,Y)
    for n,bits,height,prec in [(2,14940,10200,4800),(3,15420,11800,3760)]:
        rows=find_rows(X,Y,n,bits)
        print("degree",n,"det",determinant(rows),
              "bit lengths",verify_rows(X,Y,n,rows,height,prec))


def margins():
    # All terminating decimal bounds in the paper are rationals.
    B=30000
    check(2**158496<3**100000<2**158497,"log2(3) brackets")
    l9,u9=F('3.16992'),F('3.16994')
    low,high=F('.58496'),F('.58497')
    M=F('.027')
    check(60+F('.025')*B==M*B,"M")
    check(B*(low-4*M-F('.476'))>13,"angular value")
    check(B*(F('.028')-M)>5 and B*(F('.055')-2*M)>10,"height")
    check(B*(2*low-1-4*M-F('.061'))>12,"unrounded coupling scale")
    check(B*(1+low-2*(1-low+M)-F('.700'))>6,"square error")
    check(B*(F('.476')-M-F('.448'))>3,"standalone")
    for k,ratio in ((2,F('.892')),(3,F('.985'))):
        slope=(k*ratio-(2*k-1)*high-M)
        check(slope*B>2*k+2,"dominant term")
        check((2*low-(k+1)*(2*high-ratio)-F('.025'))*B>220+2*k,
              "large beta tail")
    for deg,H,K,E,step,spans,right in [
        (2,F('.028'),F('.0281'),F('.2239'),F('.030'),
         [F('.622'),F('.018')],F('1.71')),
        (3,F('.055'),F('.0551'),F('.1219'),F('.0068'),
         [F('.660'),F('.036'),F('.024')],F('1.68'))]:
        check(B*(K-H)>=3 and deg*E+(deg-1)*K < F('.476'),"factor")
        check(B*(E-K*(1+step)-deg*u9*step)>20,"resultant")
        for j,span in enumerate(spans,1):
            if j==1:
                check(B*((2-K)*span-(u9-2+2*K))>3,"rational length")
            else:
                check(B*(l9*j*span-2*K*(2+span))>7,"discriminant")
        check((1+step)*(1+max(spans))+step<right,"clean interval")
    # The last row is a weaker height/accuracy test for the bare angular bounds.
    for d,R,H,L,p,q,h,t in [
       (2,600,F('.028'),F('.476'),4680,10476,10200,4800),
       (3,200,F('.055'),F('.476'),3600,12568,11800,3760),
       (2,480,F('.055'),F('.448'),4755,10450,10200,4800)]:
        # Use the exact integer 9**(dR), including fractional bits.
        a,b=H*(30600+R), L*(30600-R)
        check(((2**d*9**(d*R))**a.denominator<<a.numerator)
               < 1<<(p*a.denominator),"pullback height")
        check((9**(d*R*b.denominator)<< (q*b.denominator))
              < 1<<b.numerator,"pullback value")
        check(F(2**h,2**q)+d*F(2**p,2**t)<1,"dual exclusion")
    print("Analytic, discriminant, propagation and interval margins OK")


def value(p,x):
    result=0
    for c in p[::-1]:
        result=result*x+c
    return result


def affine(p,a,b,d):
    # Coefficients of d^deg P((a X+b)/d), in increasing order.
    from math import comb
    n=len(p)-1
    return [sum(p[k]*comb(k,j)*a**j*b**(k-j)*d**(n-k)
           for k in range(j,n+1)) for j in range(n+1)]


def disc(p):
    if len(p)==3:
        c,b,a=p
        return b*b-4*a*c
    d,c,b,a=p
    return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def identities():
    rng=Random(630030)
    for _ in range(1000):
        b=rng.randrange(3,90)
        A,B=2**(b-1),3**b
        Q=F(B,A)
        q=int(Q)+1
        U=A*q-B
        theta=A/Q
        lam=F(U,A)
        beta=Q*lam
        x=Q**2-int(Q**2)
        m=q*q-int(Q**2)
        check((m-x)/2==beta+lam**2/2,"centered identity")
        a,c,xi=(rng.randrange(-100,101) for j in range(3))
        E1=a*Q**2+xi-a*q*q-c
        E2=(xi-c)*theta-2*a*U
        check(E2==theta*E1+F(a*U*U,B),"coupling")
        t=rng.randrange(1,15)
        Y=Q**2*F(9,4)**t
        y=Y-int(Y)
        J=4**t*y-9**t*x
        check(J.denominator==1,"shift integrality")
        for n in [2,3]:
            P=[rng.randint(-99,99) for i in range(n)]+[rng.randint(1,99)]
            Z=affine(P,-1,m,2)
            check(value(Z,x)==2**n*value(P,beta+lam**2/2),"centering")
            R=affine(P,9**t,int(J),4**t)
            check(value(R,x)==4**(n*t)*value(P,y),"forward transfer")
            S=affine(P,4**t,-int(J),9**t)
            check(value(S,y)==9**(n*t)*value(P,x),"reverse transfer")
            check(disc(R)==disc(P)*36**(n*(n-1)*t),"discriminant lift")
    print("1000 exact coupling, pullback and discriminant tests OK")


if __name__=='__main__':
    margins()
    identities()
    center()
