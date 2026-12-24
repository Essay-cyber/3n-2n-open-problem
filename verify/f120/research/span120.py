"""F120. Directed archimedean estimates and preparation of double-carry intervals."""
from math120 import *
from pathlib import Path
UNIT=10**9
S=1<<48
def ceil(x):return -floor(-x)
def bound(J,B,C,r,z,K):
    j,b,c=[F(i,UNIT) for i in (J,B,C)]
    d=1-b;R=1+j;lowW=floor(c*H/3)
    check(F('.36')<min(j,b,d) and max(j,b,d)<1 and 1<=c<=F('1.51'))
    for dj in [j-F(6,H),j]:
        for db in [b-F(6,H),b]:
            for dd in [d-F(6,H),d]:
                for y,sg in [(F(1,20),1),(F(19,20),-1)]:
                    check(sg*(dj/y-db/(1-y)-dd/(9-y))>0)
                    check(sg*(8*dj/(1+8*y)+db/y-dd/(1-y))>0)
    V=10*j+9*b+d;W=9*j+8*b-R
    v0,v1=rt(V*V-36*j*R);w0,w1=rt(W*W+32*b*R)
    l,u=18*j/(V+v1),18*j/(V+v0)
    a,t=(W+w0)/(16*R),(W+w1)/(16*R)
    check(0<l<=u<1 and 0<a<=t<1)
    E=R*hi(R)-sum(x*lo(x) for x in (j,b,d))
    P=E+j*hi(u)+b*hi(1-l)+d*hi(9-l)
    Q=E+b*hi(t)+d*hi(1-a)+j*hi(1+8*t)
    e=(60+2*hi(2*H+1))/H
    common=U3*max(0,1-2*(j+d)*c/3)+e
    tau=1+F(r)
    rhs=tau if z is None else lo(F(3,2)/F(z))/U2
    need=max(P+(common-min(tau,c)*L2)*3/c,Q+(common+(max(0,c-tau)-rhs)*L2)*3/c)
    goal=up9(need)+800
    g=F(goal,10**9)
    p=((P-g)*c/3+common)/L2
    q=((Q-g)*c/3+common)/L2
    slack=min(c-p,tau-p,rhs-q-max(0,c-tau))*L2
    check(slack>F(25,10**8))
    print('natural slack per index >',down(slack),'e-9')
    bands=[];prev=S
    for k in range(2,K+1):
        f=[floor(x*k/R)+1 for x in (j,b,d)]
        if sum(f)!=k+1:continue
        L=ceil(max(x/y for x,y in zip((j,b,d),f))*S)
        U=floor((R-F(3,lowW))/k*S)
        if U<=L:continue
        check(L>=S*R/(k+1) and L*lowW>=1423*S and U<=prev)
        prev=L
        D=ceil(F('1.88')*rt(F(U,S))[1]*S)
        E1=ceil(F(4,10**8)*U)
        bands.append((L,U,D,E1))
    print((J,B,C,r,z),'W0',lowW,'need-upper-1e9',up9(need),'goal',goal,'p q upper-1e9',up9(p),up9(q))
    print('K',K,'intervals',len(bands),'width lower-1e9',down(F(sum(u-l for l,u,_,_ in bands),S)))
    return f'{lowW} {ceil(g*S)} {len(bands)}\n'+''.join('%d %d %d %d\n'%row for row in bands)
if __name__=='__main__':
    out=''
    for item in [(682438777,432334602,1199900000,'.19990',None,5500),
                 (945947368,472973684,1000000000,'0','.58070',5500)]:
        out+=bound(*item)
    Path(__file__).with_name('bands120.txt').write_text(out,encoding='ascii')
    print('ARCHIMEDEAN PASS; interval sums still require sieve120.cpp')
