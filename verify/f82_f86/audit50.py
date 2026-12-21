"""Independent checks via integer kernels and explicit finite minimization."""
from math import gcd,comb,prod
from random import Random
from itertools import combinations
from period50 import need,primes,excess,carry,residue,index,band_layout,extra_factor

def egcd(a,b):
    u,v,x,y=1,0,0,1
    while b:
        t=a//b;a,b=b,a-t*b
        u,x=x,u-t*x;v,y=y,v-t*y
    if a<0:return -a,-u,-v
    return a,u,v

def trim(rows):
    # integer row operations to limit coefficient growth
    out=[];keep=rows
    for i in range(len(rows[0])):
        if not keep:break
        if not any(w[i] for w in keep):continue
        v=keep[0];new=[]
        for w in keep[1:]:
            a,b=v[i],w[i]
            if b==0:new.append(w);continue
            g,u,t=egcd(a,b)
            new.append([(a//g)*y-(b//g)*x for x,y in zip(v,w)])
            v=[u*x+t*y for x,y in zip(v,w)]
        if v[i]<0:v=[-x for x in v]
        for w in out:
            q=w[i]//v[i]
            if q:w[:]=[x-q*y for x,y in zip(w,v)]
        out.append(v);keep=new
    need(not keep)
    return out

def kernel(J,B,D,s):
    # Coefficients of (1-w)^i, in the order i=0,...,J+s-1
    H=J+s;m=B+D+1
    rows=[[int(i==j) for j in range(H)] for i in range(H)]
    for k in range(D+1,D+J):
        c=[comb(m+i,k) for i in range(H)]
        pairs=[(sum(x*y for x,y in zip(row,c)),row) for row in rows]
        a,v=pairs[0];out=[]
        for b,w in pairs[1:]:
            if not b:out.append(w);continue
            g,u,t=egcd(a,b)
            need(a*u+b*t==g)
            out.append([(a//g)*y-(b//g)*x for x,y in zip(v,w)])
            v=[u*x+t*y for x,y in zip(v,w)];a=g
        need(a!=0)
        rows=trim(out)
    need(len(rows)==s+1)
    return rows

def evaluate(J,B,D,s,points):
    m=B+D+1; A=J+D;N=J+B+D
    images=[[] for _ in points]
    coeff=[[(-1)**k*comb(m+i,k) for i in range(J+s)] for k in range(N+s+1)]
    for row in kernel(J,B,D,s):
        a=[sum(x*y for x,y in zip(f,row)) for f in coeff]
        need(not any(a[D+1:A]))
        for w,im in zip(points,images):
            Q=sum(v*(1-w)**i for i,v in enumerate(row))
            E=-sum(v*w**i for i,v in enumerate(a[A:]))
            P=sum(v*w**i for i,v in enumerate(a[:D+1]))
            need(P==(1-w)**m*Q+w**A*E)
            im.append((E,Q))
    return images

def determinant(im):
    return gcd(*(a*d-b*c for (a,b),(c,d) in combinations(im,2)))
def kernels():
    rd=Random(20261220)
    pts=[-4,0,1,2,9,25]
    for _ in range(360):
        J=rd.randint(1,10);B=rd.randint(0,12);D=rd.randint(1,10);s=rd.randint(1,12)
        d=index(J,B,D,s)
        for im in evaluate(J,B,D,s,pts):need(determinant(im)==d)
    print("integer kernel evaluations",360*len(pts))
def simultaneous():
    count=0
    for J in range(1,7):
      for B in range(0,7):
       for D in range(1,6):
        for s in range(-1,5):
            m=B+D+1;upper=J+B+D+s
            a=range(D+1)
            b=range(m,upper+1)
            def vand(lst):
                return prod(y-x for x,y in combinations(lst,2))
            div=vand(range(J+D))
            g=gcd(*(vand([*a,*c])//div for c in combinations(b,J-1)))
            for p in primes(upper):
                q=p;tot=0
                while q<=upper:
                    tot+=excess(J,B,D,s,q)
                    q*=p
                need(g%p**tot==0)
                g//=p**tot
                need(g%p!=0)
            need(g==1);count+=1
    print("Vandermonde gcd cases",count)
def modular():
    count=0
    for q in range(2,21):
        for J in range(1,q+1):
            for B in range(q):
                for D in range(1,q+1):
                    for s in range(1,q+1):
                        x=excess(J+1,B+1,D-1,s-2,q)-excess(J,B,D,s,q)
                        need(x==carry(J,B,D,s,q)==residue(J,B,D,s,q));count+=1
    print("residue cases",count)
def special():
    mask=set();num=0;slopes=0
    for B in range(3,14):
      D=B+1
      for s in range(1+D//2,D+1):
        J=2*B;N=J+B+D;m=B+D+1;A=J+D
        U,V,sp,hits=band_layout(B,D,s)
        need(all(carry(J,B,D,s,q)==int(J+s<=q<=N or B+s<q<J) for q in range(2,N+1)))
        im=evaluate(J,B,D,s,[9])[0]
        need(determinant(im)==index(J,B,D,s))
        for e,f in im:
            X=9**A*e;Z=(-8)**m*f
            need((8*X+9*Z)%U==0 and (80*X+81*Z)%V==0)
            for p,tag,q in sp:
                key=(p,tag)
                if p==2:need((f if tag=='U' else e)%2==0)
                elif tag=='V' or q>A:need(e%3==0);key=(p,'E')
                elif q<A:need(f%3==0);key=(p,'Q')
                else:need((e-f)%3==0);key=(p,'equal')
                mask.add(key)
        for n in range(3*m,3*m+3):
            form=[((-1)**m*2**(n-3*m)*e,3**(n-2*A)*f) for e,f in im]
            det=determinant(form)
            for Y in (1,5,7,11,13,17,19,23,101,99991):
                u=gcd(*(a*Y+b for a,b in form))
                need(det==u*extra_factor(B,D,s,Y,n));slopes+=1
        num+=1
    print("band evaluations",num,"vanishing slopes",slopes,"exceptions",sorted(mask))
if __name__=='__main__':
    kernels()
    simultaneous()
    special()
    modular()
    print('AUDIT PASS')
