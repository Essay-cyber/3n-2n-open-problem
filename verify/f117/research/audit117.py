"""Small exact checks for F117. Independent polynomial integrations, no libraries."""
from math import comb, factorial as fac, gcd, lcm, prod
from fractions import Fraction as Q
from itertools import product
def ok(b):
    if not b:raise ArithmeticError('audit')
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def norm(x):return max(map(abs,x))
def mix(a,b,r,s):return tuple(r*i+s*j for i,j in zip(a,b))
def vp(n,p):
    if not n:raise ArithmeticError('v(0)')
    a=0
    while n%p==0:n//=p;a+=1
    return a
def raw(J,b,d,i):
    k=J-1+i;K=fac(k+b+d+1)//(fac(k)*fac(b)*fac(d))
    def integrate(X):
        return sum(Q(K*comb(b,j)*comb(d,e)*(-1)**(j+e)*9**(d-e)*X**(k+j+e+1),k+j+e+1)
                   for j in range(b+1) for e in range(d+1))
    P,T=integrate(1),integrate(9)
    E=T/9**(J+d+i);R=(P-T)/(-8)**(b+d+1)
    ok(E.denominator==R.denominator==1)
    return 9**i*int(E),int(R)
rows=caps=tags=0
for J,b,d in product(range(1,13),range(1,6),range(1,6)):
    N=J+b+d
    B=comb(N,J)*comb(N-J,b)
    R=[raw(J,b,d,i) for i in range(13)]
    D=det(R[0],R[1]);ok(abs(D)==B)
    den=1
    for i in range(11):
        C=10*(J+i+1)+9*b+d
        ok(mix(R[i],R[i+1],-9*(N+i+1),C)==mix(R[i+2],R[0],J+i+1,0))
        p=Q(det(R[i+2],R[1]),D);q=Q(det(R[0],R[i+2]),D)
        ok(mix(R[0],R[1],p,q)==R[i+2])
        den=lcm(den,p.denominator,q.denominator)
        m=i+1
        ok(gcd(B,prod(range(J+1,J+m+1)))%den==0)
        if i==0:ok(den==(J+1)//gcd(J+1,C,9*(N+1)))
        rows+=1
        for prime in [2,3,5,7,11,13,17,19,23,29]:
            if prime>m:ok(vp(den,prime)<=vp(comb(J+m,m),prime))
            caps+=1
    for p in (5,7,11,13,17,19,23):
        if max(J,b,d)<p and p<=N<2*p:
            # K integral with the single carry and tag (0,0,0).
            # L_i(T) is proportional to T*int_0^9 + x*(int_0^1-int_0^9).
            if N+1>=2*p:continue
            for i in (0,1):
                E,Q0=R[i]
                T=9**(J+d)*E
                P=T+(-8)**(b+d+1)*Q0
                ok((9*P-T)%p==0)
            tags+=1
print('recurrences / denominator bounds / tag pairs',rows,caps,tags)
# Exact implication under the two determinant and scalar size tests.
# Toy x=B/A, v, u, g, projective modulus P, scalar modulus R.
tests=success=fail=0
for A,B in [(8,27),(16,81),(32,243)]:
    for uu in [(1,2),(2,-1),(3,1)]:
        for g in (3,6,12,18):
            u=mix(uu,uu,g,0)
            for P in (5,7,11):
                # Build v so u and v are projectively equal mod P.
                d0=(P,0) if abs(uu[1])==1 else (0,P)
                Y=B//A+1
                v=mix(d0,u,1,-Y)
                U=mix(u,u,Q(1,3),0)
                R=P;g2=g&-g
                ok(gcd(g,P)==1 and abs(det(uu,v))==P)
                for i,j in product(range(-3,4),repeat=2):
                    z=mix(d0,(i,j),1,3*g2)
                    if det(u,z)%P or (det(U,z)-det(U,v))%(3*P):continue
                    for a in range(1,2*A+1):
                        tests+=1
                        exact=(B+a)%A==0 and z==mix(v,u,1,(B+a)//A)
                        diff=mix(mix(z,v,A,-A),u,1,-(B+a))
                        passed=(abs(det(U,z)-det(U,v))<3*P and
                                norm(diff)<R*norm(uu) and all(t%R==0 for t in diff))
                        ok(passed==exact)
                        if passed:success+=1
                        else:fail+=1
ok(success>0 and fail>0)
print('toy lift tests / accepted / rejected',tests,success,fail)
# Late short pairs at different steps. Verify both identities with arbitrary signs.
tot=0
for j,l in product(range(7),repeat=2):
    for r0,h0,a,c,t1,t2 in product([1,3],[-3,2],[1,2],[-2,1],[1,2],[1,3]):
        r,h=t1*a,t1*2**j*c
        r1,h1=t2*a,t2*2**l*c
        N=r0*h1-2**l*r1*h0;D=r0*h-2**j*r*h0
        ok(h*N==h1*D and 2**j*r*N==2**l*r1*D)
        tot+=1
print('transfer checks',tot)
print('F117 AUDIT PASS')
