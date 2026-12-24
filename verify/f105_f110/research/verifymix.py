"""Pure rational arithmetic verification of modular outputs and image saturation."""
from deep import load,scale,check,F,lcm,gcd,flog,v
from exact import cross,dot
from itertools import combinations
import json
def orders(E):return [v(E,p) for p in (2,3,5,7,17)]
def verify(n,m,ps,y,deep):
    t=load(n)[:m];z=y[2];check(m==len(z))
    P,Q,R=[sum(F(q*x[j],e) for q,(_,e,x) in zip(z,t)) for j in range(3)]
    check(P>0 and P*R>Q*Q)
    a,b,c=R/9**n,2*(Q-R)/6**n,(P-2*Q+R)/4**n
    E=lcm(a.denominator,b.denominator,c.denominator)
    h=gcd(*(int(t*E) for t in (a,b,c)))
    g=lambda x:(a*x*x+b*x+c)*E/h
    x=F(3,2)**n
    T=lcm(P.denominator,Q.denominator,R.denominator)
    check(lcm(*(e for k,e,u in t))%T==0)
    check(all(T%p and E%p for p in ps))
    check([flog(max(g(x),g(x+F(3,4)**n))),flog(max(map(abs,z)))]==y[:2])
    if deep:check([flog(E),orders(E),flog(T),orders(T)]==y[3:])
    else:check([flog(T),orders(T)]==y[3:5])
    if len(ps)==5:
        init=t[0][1]
        extra=T//gcd(init,T)
        print(n,m,'new factors vs initial',extra,'max input bits',y[1]+1,'height',y[0],'Ebits',flog(E)+1,'Tbits',flog(T)+1)
def smith(n):
    rows=scale(n,load(n))
    for m in [3,4]:
        t=rows[:m]
        E=lcm(*(e for k,e,x in t))
        V=[[y*(E//e) for y in x] for k,e,x in t]
        s1=gcd(*(gcd(*a) for a in V))
        s2=gcd(*(gcd(*cross(a,b)) for a,b in combinations(V,2)))//s1
        s3=gcd(*(dot(cross(a,b),c) for a,b,c in combinations(V,3)))//s1//s2
        check(s2%s1==s3%s2==0)
        I=1
        for s in [s1,s2,s3]:I*=s//gcd(s,E)
        check((I==1)==(m==4))
        print(n,m,'index floorlog',flog(I),'s3 divides E',E%s3==0)
if __name__=='__main__':
    for n in (225,282,447):smith(n)
    for f,count in [('mix',9),('deep',12)]:
        data=[json.loads(line) for line in open(f+'.jsonl')]
        check(len(data)==count)
        for rec in data:verify(*rec,f=='deep')
    print('COMBINATION PASS')