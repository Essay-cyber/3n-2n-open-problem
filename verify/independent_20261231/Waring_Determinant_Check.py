"""Checks for Waring_Determinant_20261229.md. Python >= 3.10, standard library.
Use python -B -O Waring_Determinant_Check.py. No floating-point tests.
"""
from fractions import Fraction as F
from math import gcd
from collections import Counter


def check(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def ceildiv(a, b):
    return -(-a//b)


def ceiling_log3(num, den=1):
    a, b = -1, 1
    while 3**b * den < num:
        b *= 2
    while b-a > 1:
        c = (a+b)//2
        if 3**c * den >= num:
            b = c
        else:
            a = c
    return b


def best(z, r, B):
    """Last ordinary convergent to z/r with denominator at most B."""
    a,b = z,r
    p0,p1,q0,q1 = 0,1,1,0
    while b:
        t,s = divmod(a,b)
        p,q = t*p1+p0,t*q1+q0
        if q>B:
            break
        p0,p1,q0,q1 = p1,p,q1,q
        a,b = b,s
    e = z*q1-r*p1
    check(gcd(p1,q1)==1 and 1<=q1<=B and abs(e)*(B+1)<=r)
    return p1,q1,e


def brute(z,r,B):
    def item(t):
        g = (2*z*t+r)//(2*r)
        e = z*t-r*g
        return abs(e),t,g,e
    _,q,p,e = min(item(t) for t in range(1,B+1))
    return p,q,e


def inspect(H,Q,slow=False):
    Y=ceildiv(H,Q)
    A=Q*Y-H
    C=3**ceiling_log3(H,Q)
    R=C*C
    S=H//R
    check(3<=S and R*S==H and 1<Y<=C and Y<Q)
    prim=0<A<Y and Y%3!=0
    mid=best(2*Q-1,2*R,C)
    g,h,e=mid
    check((g==S and abs(e)<h)==prim,'midpoint',H,Q,mid)
    if slow:
        check(mid==brute(2*Q-1,2*R,C))
    if not prim:
        return None
    check(mid==(S,Y,2*A-Y) and Y<C<3*Y and gcd(S,Y)==1)
    check(3**ceiling_log3((2*C+1)*H,2*Q)==R)
    U=pow(Y,-1,S)
    ks=[]; rows=[]; short=[]
    for j,sign in enumerate((1,-1)):
        E=sign*(A-j*Y)
        z=Q-j
        row=best(z,R,2*C)
        if slow:
            check(row==brute(z,R,2*C))
        g,h,e=row
        rows.append(row)
        k=sign*(Y*g-S*h)
        ks.append(k)
        check(0<=k<=2 and sign*Y*e==E*h-k*R and abs(e)<=E)
        check((k==0)==(g==S and h==Y))
        if k==2:
            check(h>Y and g%2==1 and (h-Y)%2==0 and 3*abs(e)<E)
            check(E*(6*C+Y)>6*R)
        sm=best(z,R,C)
        short.append(sign*(Y*sm[0]-S*sm[1]))
        # Recover the winner independently by the normalized candidate rule.
        choices=[(E,Y,S)]
        for d in (1,2):
            for m in range(6):
                b=m*S+(sign*d*U)%S
                t,rem=divmod(b*Y-sign*d,S)
                check(rem==0 and t>0)
                if t<=2*C:
                    choices.append((abs(z*t-R*b),t,b))
        check(min(choices)==(abs(e),h,g))
        t=2*C-(2*C+sign*pow(S,-1,Y))%Y
        check(2*C-Y<t<=2*C and ((k==0)==(R>=(t+Y)*E)))
    check(min(short)>=0 and sum(short)<=1)
    (g,h,_),(b,t,_)=rows
    D=g*t-b*h
    check(0<=D<=5 and sum(ks)<=2 and D*Y==ks[0]*t+ks[1]*h)
    if D==0:
        check(ks==[0,0] and 9*C>10*Y)
    elif D==1:
        check(sum(ks)==1 and R<2*C*Y+Y*Y)
    elif D==2:
        check(2 in ks and 6*R<6*C*Y+Y*Y)
    else:
        check(ks==[1,1] and g+b==D*S and h+t==D*Y)
        check(4*R<(D+2)*Y*Y and D*Y<4*C)
        check((D+2)*A*(Y-A)>=R)
    return D


def finite():
    # Check both signs, ties, and the single-fraction gate.
    for z in range(1,90):
        for r in (9,18,27,54,81,162):
            for B in (3,5,8,9):
                x=best(z,r,B)
                y=brute(z,r,B)
                check((abs(x[2]),x[1])==(abs(y[2]),y[1]))
    counts=Counter()
    for n in range(10,21):
        H=3**n
        Q=2**n
        y0=H//Q
        for y in range(max(5,y0//2),min(2*y0,3**((n-1)//2))+1):
            if y%3==0:
                continue
            q=ceildiv(H,y)
            if q<=y:
                continue
            d=inspect(H,q,slow=(n<=13))
            check(d is not None)
            counts[d]+=1
    check(set(counts)==set(range(6)))
    print('changing Q, histogram:',dict(sorted(counts.items())))
    fixed=0
    for n in range(32,321):
        fixed+=inspect(3**n,2**n) is not None
    print('fixed Q, indices 32..320: primitive hits',fixed)
    for n in (512,818,1200):
        H=3**n
        for y in range(H//2**n-9,H//2**n+10):
            if y%3:
                check(inspect(H,ceildiv(H,y)) is not None)
        check(inspect(H,2**n) is None)
    print('large-index identities: OK')


def box(r0,a0,u0,D):
    # All three coordinates have radius 1/10000. Allow an independent
    # perturbation <=1/100000 in x for the finite correction k/(SY).
    z=F(1,10000)
    eps=F(1,100000)
    r=F(r0,1000)
    a=F(a0,1000)
    u=F(u0,1000)
    lo,hi=r-z,r+z
    winners=[]
    for sign in (1,-1):
        b=a if sign==1 else 1-a
        choices=[(b-z,b+z,True,0,0)]
        for k in (1,2):
            mid=sign*k*u
            base=mid//1
            check(base==(mid-k*z)//1==(mid+k*z)//1)
            for m in range(6):
                x=m+mid-base
                l,h=x-k*z-eps,x+k*z+eps
                check(l>0)
                if l>2*hi:
                    continue
                low=(b-z)*l-k*hi*hi
                high=(b+z)*h-k*lo*lo
                choices.append((max(F(0),low,-high),max(-low,high),h<=2*lo,k,m))
        choices.sort()
        L,U,valid,k,m=choices[0]
        check(valid and U<choices[1][0],r,a,u,choices[:2])
        winners.append((k,m))
    (k,m),(v,p)=winners
    d=m+p+1 if k==v==1 else k+v
    check(d==D)
    print('box',D,'winners (k,m)',winners)


def controls(n,ell,targets,limit):
    H=3**n
    Q=2**n
    W=2**ell
    # I = [X-2T,X-T] with T=X/(4W). Test the first few lattice points.
    start=ceildiv(H*(4*W-2),4*W*Q)
    end=H*(4*W-1)//(4*W*Q)
    found={}
    for offset in range(min(limit,end-start+1)):
        y=start+offset
        if y%3==0:
            continue
        q=ceildiv(H,y)
        A=q*y-H
        # The interval criterion {-H/(Wy)} in (0,1/W).
        check((q%W==0)==(0<(-H)%(W*y)<y))
        if q%W:
            continue
        check(0<(q-Q)*W<Q and q.bit_length()==Q.bit_length())
        d=inspect(H,q)
        check(d is not None)
        if d in targets:
            found.setdefault(d,offset)
        if len(found)==len(targets):
            break
    print('n, ell, offsets:',n,ell,dict(sorted(found.items())))
    check(set(found)==set(targets),n,found)


if __name__=='__main__':
    # 1/18 < log_2(9/8)/3, exactly.
    check(2*8**6<9**6)
    for d,(r,a,u) in enumerate(((1115,555,234),(1115,940,380),
                                 (1115,993,610),(1115,500,499),
                                 (1115,500,100),(1260,500,490))):
        box(r,a,u,d)
    finite()
    controls(902,8,range(5),700_000)
    controls(525,8,[5],150_000)
    controls(78,78//18,[5],500_000)
