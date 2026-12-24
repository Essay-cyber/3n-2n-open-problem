"""Verify the interval minima without trusting the basis-reduction algorithm."""
from audit import affine,det,check,rpart
from math import gcd,prod
from itertools import product
from fractions import Fraction as F
from height import flog
import json
def coeff(B,z):
    return [sum(e*g for e,g in zip(z,col)) for col in zip(*B)]
def form(n,z):
    a,b,c=z;check(b%2==0)
    x=6**n;y=x+3**n;s=4**n
    left=a*x*x+b*x*s+c*s*s
    right=a*y*y+b*y*s+c*s*s
    cross=a*x*y+b//2*s*(x+y)+c*s*s
    return left,cross,right
def uv(n,p):
    a,b,c=p;x=6**n;y=x+3**n;s=4**n
    val=max(abs(a*t*t+b*t*s+c*s*s) for t in (x,y))
    if (2*a*x+b*s)*(2*a*y+b*s)<0:val=max(val,F(abs(4*a*c-b*b)*s*s,4*abs(a)))
    return val
def testmin(n,B,w,pos):
    W=[form(n,t) for t in B]
    h,z,h0,norm,sign,square,box=w
    A=coeff(B,z);a,b,c=A
    v=uv(n,A);content=gcd(*A)
    check(flog(F(v,16**n))==h and flog(content)==h0 and flog(F(v,16**n*content))==norm)
    check(sign==int(4*a*c>b*b))
    if pos:check(a>0 and 4*a*c>b*b)
    for i in range(3):
        cof=[det(W[:i]+[[int(j==k) for j in range(3)]]+W[i+1:]) for k in range(3)]
        h1,h2,h3=map(abs,cof)
        check(box[i]==v*(h1+(1 if pos else 3)*h2+h3)//abs(det(W)))
    for t in product(*(range(-i,i+1) for i in box)):
        if not any(t):continue
        A=coeff(B,t);a,b,c=A
        if pos and not (a>0 and 4*a*c>b*b):continue
        check(uv(n,A)>=v)
def pull(V,D,R,p):
    (a,b),(c,d)=V;x,y,z=p
    check(y%2==0)
    def q(i,j,k,l):
        t=(x*i*k+y//2*(i*l+j*k)+z*j*l)*R
        check(t%D**2==0);return t//D**2
    return q(d,-c,d,-c),q(d,-c,-b,a),q(-b,a,-b,a)
def decode(H):
    a,b,c=H
    X,Y=(1,0),(0,1)
    while True:
        if a>c:
            a,c=c,a;X,Y=Y,X
        if abs(2*b)<=a:break
        t=(2*b+a)//(2*a)
        X=tuple(x+t*y for x,y in zip(X,Y))
        c+=t*t*a-2*t*b;b-=t*a
    s=1 if b>=0 else -1
    U=[X,Y,tuple(x+s*y for x,y in zip(X,Y))]
    w=[a-abs(b),c-abs(b),abs(b)]
    check(min(w)>=0 and gcd(X[0]*Y[1]-X[1]*Y[0],0)==1)
    check(tuple(sum(k*j[i]*j[l] for k,j in zip(w,U)) for i,l in ((0,0),(0,1),(1,1)))==H)
    return w,U
if __name__=='__main__':
    seen=set()
    with open('three.jsonl','w') as out:
        for line in open("minima.jsonl"):
            n,J,b,mode,B,anyv,ps=json.loads(line)
            V=affine(n,J,b);(a,e),(c,d)=V;D=abs(a*d-e*c)
            R=D if mode=='full' else rpart(D,J+n//3-1)
            check(abs(det(B))*R**2==2*D**3)
            for p in B:pull(V,D,R,p)
            testmin(n,B,anyv,False);testmin(n,B,ps,True)
            p=coeff(B,ps[1]);H=pull(V,D,R,p)
            w,U=decode(H)
            check((n,J,mode) not in seen);seen.add((n,J,mode))
            if mode=='full':
                check(ps[0]<0)
                print(json.dumps([n,J,b,p,w,U]),file=out)
                print(n,J,anyv[0],ps[0],'bits U,w, positive weights',max(abs(x).bit_length() for q in U for x in q),max(w).bit_length(),min(w)>0)
    check(len(seen)==20)
    print('MINIMA PASS')