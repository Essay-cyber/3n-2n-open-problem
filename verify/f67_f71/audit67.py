"""Proof checks and exact small experiments for F67--F71."""
from lattice67 import *


def case(M,B):
    s=(1964*M+9999)//10000;s+=int(s%2==0)
    return s,levels(M,B,s)
def bands_test():
    count=steps=0
    for M in range(90,481):
        B=(473*M+500)//1000
        s,js=case(M,B)
        if not (F(47,100)<F(B,M)<F(48,100)):continue
        Q=list(powers(2*B+M))
        prev=set()
        for j in sorted(set(js),reverse=True):
            band={(p,q) for p,q,c in conditions(M,B,s,j,Q)}
            expected={(p,q) for p,q in Q if carry(2*B-j,B-j,M-B+j,s+2*j,q)}
            need(band==expected and prev<=band)
            count+=len(Q);steps+=1;prev=band
    print('chains: shifted indices, independent prime-power decisions',steps,count)
def test_orientation(entries,n,M,B,x,L,Y):
    P,b=crt(entries,n)
    rows=full(entries,n,M,B)
    for a,c in rows:need((a*b+c)%P==0)
    T,den=metric(x,L)
    f,g,a,v,h=reduce(rows,T)
    H=abs(det(*rows))
    D=gcd(*(r[0]*Y+r[1] for r in rows))
    mult=D//gcd(P,Y-b)
    need(mult%gcd(Y,3**(n-2*(M+B)))==0 and 12*gcd(Y,3**(n-2*(M+B)))%mult==0)
    par=f[0]*Y+f[1]==0
    k=H//D
    need(k*D==H)
    end=(k,-k*Y)
    e=dot(T(end),T(end))
    # Every nonparallel vector has norm at least area / norm(kernel).
    if e < H*L*den**2:need(par)
    if 3*e**2>4*(H*L*den**2)**2:need(not par)
    y=(x-Y)/L
    cost=v if par else a
    # squared individual excess before sin correction >= sin / (1+theta^2)
    need(cost*(1+y*y)>=den**2*D**2)
    if par:
        need(a==e)
        need(F(cost,den**2)*(1+y*y)*(a*v-h*h)==D**2*a*v)
    return par, f
def tests():
    cnt=pos=neg=0
    for M,B in [(105,50),(189,89),(277,131),(628,297),(1000,473),(2000,946)]:
        s,js=case(M,B)
        n=3*(M+1)
        x=F(3,2)**n; L=F(3,4)**n
        Y=int(x)+1
        pp=list(powers(2*B+M))
        changes=0;last=None;cache={}
        for i,j in enumerate(js,1):
            if M>277 and i not in (1,59,62,106,107,148,149,150,151,152,153,167,168,256):continue
            if j not in cache:
                e=conditions(M,B,s,j,pp)
                cache[j]=e
                _,f=test_orientation(e,n,M,B,x,L,Y)
                if i<=150 and last and det(f,last)!=0:changes+=1
                last=f
                for v in [F(1,5),F(1,2),F(2)]:
                    xx=Y-L*v
                    a1,_=test_orientation(e,n,M,B,xx,L,Y)
                    if prod(p for p,q,c in e)*3**(n-2*(M+B))*L*5<1: need(a1)
                cnt+=4
            if i in [59,62,150,167]:
                P,b=crt(cache[j],n)
                if 2*P*L<1:
                    for x0 in [x,Y-L/2,Y+L/3,Y-2*L]:
                        ok,code,q,h=cf_test(x0,L,P,b)
                        good=0<Y-x0<=L
                        need(ok==good)
                        if good:
                            need(q==P//gcd(P,Y-b) and h>1/L-P)
                            pos+=1
                        else:neg+=1
        print('n, sampled j, switches in sampled prefix',n,len(cache),changes)
    print('Gauss/determinant tests, CF yes/no',cnt,pos,neg)
def sharp():
    # Dyadic centres close to an integer on both sides of the exact boundary.
    yes=no=skip=0
    for M,B in [(189,89),(277,131),(628,297),(1000,473)]:
        s,js=case(M,B);n=3*(M+1);L=F(3,4)**n;x=F(3,2)**n
        Y=int(x)+1
        a=int(x)
        pp=list(powers(M+2*B))
        for j in set(js[58:62]):
            rows=full(conditions(M,B,s,j,pp),n,M,B)
            H=abs(det(*rows))
            if 16*(H*L)**2*x>=1:
                skip+=1
                print("outside angle bound, check exact shortest length only",n,j)
            for delta in [a-1,a+1,a+2,-a,1]:
                x0=Y-F(delta,2**n)
                need(2*H*L<1 and L<F(1,8))
                ok,f=gauss_test(rows,x0,L)
                norm2=(f[0]*(x0+L/2)+f[1])**2+(f[0]*L/2)**2
                need((2*norm2<=gcd(*f)**2*L**2)==(0<Y-x0<=L))
                if 16*(H*L)**2*x>=1:continue
                need(ok==(0<Y-x0<=L))
                yes+=ok;no+=not ok
    print('angle tested yes/no, excluded layers, shortest tests',yes,no,skip,yes+no+5*skip)
def tinycf():
    hits={'edge':0,'in':0,'out':0}
    for n in range(5,15):
        for P in range(1,17):
            L=F(1,2*P+3)
            for b in range(P):
                for t in [1,3,5,7,11,13]:
                    x=F(2**n*(n+2)-t,2**n)
                    y=int(x)+1
                    ok,code,_,_=cf_test(x,L,P,b)
                    need(ok==(y-x<=L))
                    hits[code]+=1
    print('CF branches',hits)
if __name__=='__main__':
    tests();sharp();tinycf();bands_test();print('ALL EXACT AUDITS PASS')

