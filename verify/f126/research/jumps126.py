"""F126. Jump congruences, synthetic tests and witness allocation."""
from carry126 import *
def find_boundary(left,right,H):
    # Interval length < 1/H^2. Midpoint has any interior boundary as a convergent.
    check(0<left<right and (right-left)*H*H<1)
    x=(left+right)/2
    a,b=x.numerator,x.denominator
    P,Q,p,q=0,1,1,0
    while b:
        t,r=divmod(a,b)
        P,Q,p,q=p,q,t*p+P,t*q+Q
        if q>H:break
        if left*q<p<right*q:return (p,q)
        a,b=b,r
    return None
def jump(U,h,r,s):
    c=gcd(h,U);q=h//c
    return c%s==0 and ((U//s)*r-1)%q==0
def cfnext(U,h,y):
    # Exact CF of (U-1/y)/h. Do not call endfloor to compute the digit.
    c=gcd(U,h);X=(U-1/y)/h
    a,b=X.numerator,X.denominator
    P,Q,p,q=0,1,1,0
    while b:
        z,r=divmod(a,b)
        P,Q,p,q=p,q,z*p+P,z*q+Q
        if q>h:
            check((P,Q)==(U//c,h//c))
            return z
        a,b=b,r
    raise ValueError("missing next digit")
def allocate(U,pool,points,fresh=()):
    marked=[1]*6; used=set()
    for r,s in points:
        # If no boundary has this denominator, skip it.
        if gcd(U,prod(pool))%s:continue
        available=[]
        for candidates in (pool,fresh):
            for p in candidates:
                if p not in used and U%p and (U*r-s)%p:
                    available.append(p);used.add(p)
                    if len(available)==6:break
            if len(available)==6:break
        check(len(available)==6)
        for i,p in enumerate(available):
            marked[i]*=p
    return balance([p for p in pool if p not in used],seed=marked)
def experiments():
    H=240;tot=marked=nonint=one=0
    for h in range(1,H+1):
        for U in (1,5,15,35,97,123457,4*h,3*h+1):
            c=gcd(h,U);q=h//c
            prev=1 if q==1 else pow(U//c,-1,q)
            for ofs in (0,1):
                y=F((1000*c)*q+prev+ofs,c)
                d=F(1,10*H**2)
                left,right=y-d,y+d
                r,s=find_boundary(left,right,H)
                check((r,s)==(y.numerator,y.denominator))
                a,b=cfnext(U,h,left),cfnext(U,h,right)
                check(a==endfloor(U,h,left) and b==endfloor(U,h,right))
                check((b>a)==jump(U,h,r,s))
                check(b-a in [0,1])
                tot+=1;marked+=int(b>a);nonint+=int(b>a and s>1)
                one+=int(b>a and q==1)
    print("injected windows",tot,"jumps",marked,"fractional",nonint,"q=1",one)
    # All moduli see the same variable. Include fractional and integer jumps.
    count=0
    for U in [11,33,101*103,101*103*107,120121]:
        hs=[101,103,107,109,113,127]
        for i in range(6):
            h=hs[i];c=gcd(U,h);q=h//c
            prev=1 if q==1 else pow(U//c,-1,q)
            y=F(1000*c*q+prev,c);d=F(1,1000000)
            a,b=y-d,y+d
            r,s=find_boundary(a,b,127)
            vectors={tuple(cfnext(U,t,z) for t in hs) for z in (a,(a+y)/2,y,(b+y)/2,b)}
            check(len(vectors)==2 and all((cfnext(U,t,b)>cfnext(U,t,a))==jump(U,t,r,s) for t in hs))
            count+=1
    print("multi-group windows",count)
def witness():
    pool=[p for p in primes(5000) if 3000<p<=5000]
    other=[p for p in primes(8000) if p>5000]
    Ps=prod(pool)
    for i,U in enumerate([7,prod(pool[:10]),Ps]):
        points=[]
        for j in range(15):
            s=1 if i==0 or j%2==0 else pool[0]
            r=s*(Ps**2+j*3)+1
            points.append((r,s))
        hs=allocate(U,pool,points,other)
        check(prod(hs)%Ps==0 and all(gcd(x,y)==1 for x,y in combinations(hs,2)))
        check(all(not jump(U,h,r,s) for h in hs for r,s in points))
        print('allocation case',i,'points',len(points),'fresh used',sum(prod(hs)%p==0 for p in other))
if __name__=='__main__':
    experiments();witness()
    print('F126 jump tests PASS')
