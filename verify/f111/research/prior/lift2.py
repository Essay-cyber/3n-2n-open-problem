from math import comb,gcd
from triple import check,build,poles,lcm,F,v,height
from mix import load
def negativebinom(b,d):
    p=17
    S,T=1,0
    # polynomial product digitwise, keeping full and below-prefix sums
    full=1;mom=0;small=smallmom=0
    j=d+1;u=1
    while j or b:
        a=b%p;m=j%p
        z=[comb(a+i,i)*(-1)**i%p for i in range(17)]
        sum0=sum(z);m0=sum(i*v for i,v in enumerate(z))*u
        sum1=sum(z[:m]);m1=sum(i*v for i,v in enumerate(z[:m]))*u
        small,smallmom=(full*sum1+small*z[m])%p,(mom*sum1+full*m1+smallmom*z[m]+small*m*z[m]*u)%p
        full,mom=full*sum0%p,(mom*sum0+full*m0)%p
        u=0;b//=p;j//=p
    return small,smallmom
def lift():
    for b,d in [(44,49),(42,68),(8,13)]:
        U,V=[sum((-1)**j*comb(b+j-1,j) for j in range(k,d+1,2))%17 for k in [d%2,1-d%2]]
        z=[0]*(2*b+b+d+1)
        for i in range(b+1):
            for j in range(d+1):
                z[2*b+i+j]+=(-1)**(i+j)*comb(b,i)*comb(d,j)*9**(d-j)
        x,y=[sum(z[i*17]*pow(t,i,17)*pow(i,-1,17) for i in range(1,(len(z)-1)//17+1))%17 for t in (1,9)]
        for s in range(1,41):
            w=17**s
            S,T=negativebinom(b*w,d*w)
            S1,T1=negativebinom(b*w+1,d*w)
            check(S==U and S1==(U-9*V)%17 and (S1-T1-U)%17==0)
            r=(U+3*S1)*pow(18*U,-1,17)%17
            check(r*x*y%17!=0)
        print('b d U V I1 I9 ratio k',b,d,U,V,x,y,r,17-r)
    print("LIFT PASS")
def order(t,p):
    k,e,x=t;return v(e,p)
def col(t,p):
    j,e,x=t;h=v(e,p)
    return [(u*pow(e//(p**h),-1,p))%p for u in x]
def pair(n):
    t=load(n)
    base=t[0];wins=[]
    for i,(k,e,X) in enumerate(t):
        for l,f,Y in t[i+1:]:
            if v(e,17)!=v(f,17):continue
            for u in range(1,17):
                a,b=col((k,e,X),17),col((l,f,Y),17)
                if any((x+u*y)%17 for x,y in zip(a,b)):continue
                z=[F(x,e)+u*F(y,f) for x,y in zip(X,Y)]
                E=lcm(*(w.denominator for w in z));H=height(z,n)
                check(H[6] and E>1 and lcm(e,f)%E==0)
                wins.append((v(e,17)-v(E,17),-max(abs(k),abs(l)),[k,l,u,v(e,17),v(E,17),H[-1]]))
    print('pair n shift1 shift2 u before after norm',n,*max(wins)[2])
if __name__=='__main__':
    lift()
    for n in (225,282,447):pair(n)
