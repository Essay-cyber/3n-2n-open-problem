"""Exact finite audits. Uses no float and no external packages."""
from math import gcd,prod,comb
from estimate72 import F,check,rows
from rank75 import extra
from lattice67 import levels,conditions,powers,crt,full,det,cf_test
def floor(x):return x.__floor__()
def integ(J,B,D,i):
    k=J-1+i;N=J+B+D
    # Direct polynomial expansions of the two beta integrals, at w=9.
    P=sum((-1)**t*comb(k+t,t)*comb(N+i,D-t)*9**(D-t) for t in range(D+1))
    Q=(-1)**D*sum(comb(k+D-t,D)*comb(B+t,B)*9**t for t in range(k+1))
    return P,Q
def eligible(J,B,D,p):
    m=B+D+1;N=J+B+D
    if max(m,J)<p<=N:return 1
    if p>max(B,D) and 3*p>N+1 and p<min(J,m):return 2
    return 0
def run():
    rat=nondiv=0
    total=local=samples=pairs=test3=level2=count=0
    for M in [73,113,171,236,311,432]:
        B0=(473*M+500)//1000;s=(1964*M+9999)//10000;s+=1-s%2
        js=levels(M,B0,s)
        n=3*M+3+M%3
        X=3**n;Z=2**n;L=F(X,Z**2)
        pw=list(powers(2*M))
        for name,j,u,v in rows+extra:
            J,B,D=[floor(z*M) for z in (j,u,v)]
            N=J+B+D;m=B+D+1;A=J+D
            a=max(0,3*m-n);t=n+a
            G=prod(p for p,q in pw if N//q-J//q-B//q-D//q==2)
            level2+=sum(p!=q for p,q in pw if N//q-J//q-B//q-D//q==2)
            U=[(p,p,eligible(J,B,D,p)) for p,q in pw if p==q and p>=5 and eligible(J,B,D,p)]
            W,r=crt(U,n)
            check(gcd(G,W)==1)
            poly=[integ(J,B,D,i) for i in (0,1)]
            check(det(*poly)!=0)
            Frows=[]
            for i,(P,Q) in enumerate(poly):
                h=min(n,2*(A+i))
                check(P%G==Q%G==0 and (P-(-8)**m*Q)%(G*9**(A+i))==0)
                for p,q,c in U:
                    check(((-8)**m*Q-(1-9**c)*P)%p==0)
                    local+=1
                f=(-1)**m*2**(t-3*m)*P-2**t*Q
                b=X*Q
                check(f%(G*3**h)==b%(G*3**h)==0)
                Frows.append((f//(G*3**h),b//(G*3**h)))
            check(det(*Frows)!=0)
            for y in [X//Z, X//Z+1, r, r+W, r+W//max(1,U[-1][0])]:
                Y=y-y%(2**a)
                if y in (r,r+W):
                    Y=y+(-y*pow(W,-1,2**a)%(2**a))*W
                divisor=gcd(Y-r,W)
                for i,(f,b) in enumerate(Frows):
                    P,Q=poly[i];h=min(n,2*(A+i))
                    num=(-1)**m*(Y//(2**a))*2**(t-3*m)*P-(Z*Y-X)*Q
                    check(num==(f*(Y//2**a)+b)*G*3**h)
                    check(num%(G*3**h*divisor)==0)
                samples+=1
            total+=1
            if u+v!=1:continue
            for i in [59,76,108,123,150,167,185,220,256]:
                entries=conditions(M,B0,s,js[i-1],pw)
                W1=prod(p for p,q,c in entries if p>=5 and p==q and eligible(J,B,D,p)==c)
                gain=3**min(n-2*(B0+M),max(0,n-2*(A+1)))
                basis=full(entries,n,M,B0)
                for hrow in basis:
                    for probe in Frows:
                        check(det(hrow,probe)%(gain*W1)==0)
                        test3+=int(gain>1);pairs+=1
                P0,b0=crt(entries,n)
                check(P0%W1==0)
                for num,den in ((-1,2),(3,7),(5,P0//W1),(7,2*P0)):
                    g=gcd(den,P0//W1)
                    if P0%den==0:check(den//g==gcd(den,W1))
                    T=F(b0)+F(P0*num,den)
                    vals=[den*(f*T+b) for f,b in Frows]
                    check(any(vals) and all(v%(W1*g)==0 for v in vals))
                    rat+=1
                    nondiv+=int(P0%den!=0)
                if P0*2*L<1 and Z>P0:
                    ok,_,q,hnext=cf_test(F(X,Z),L,P0,b0)
                    check(ok==(0<Z*(X//Z+1)-X<F(X,Z)))
                    count+=1
    print("parameter sets",total,"higher power carry levels",level2)
    print("local congruences",local,"integer substitutions",samples)
    print("wedge divisibility",pairs,"with factor 3",test3,"CF tests",count)
    check(rat==1728 and nondiv>=864)
    print("rational substitutions",rat,"denominator not dividing modulus",nondiv)
    print("EXACT AUDIT PASS")
if __name__=='__main__':run()

