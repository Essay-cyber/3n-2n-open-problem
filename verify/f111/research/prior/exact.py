from gram import endpoints,forms,lattice,shortest,check,F,gcd,flog,det,isqrt
from itertools import product
import json
def cross(x,y):
    a,b,c=x;u,v,w=y
    return (b*w-c*v,c*u-a*w,a*v-b*u)
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def lin(B,z):return [dot(col,z) for col in zip(*B)]
def mag(w):
    a,b,c=w
    # Values at endpoints and any internal stationary point, scaled by 16^n.
    g=max(abs(a),abs(c))
    if (a-b)*(c-b)>0:g=max(g,F(abs(a*c-b*b),abs(a-2*b+c)))
    return g
def pd(w):
    a,b,c=w
    return a>0 and a*c>b*b
def minima(n,B):
    W=[endpoints(n,f) for f in B]
    C=[cross(W[(i+1)%3],W[(i+2)%3]) for i in range(3)]
    d=abs(dot(C[0],W[0]))
    def box(m,h):
        return [int((abs(i)+h*abs(j)+abs(k))*m//d) for i,j,k in C]
    def allz(L):return product(*(range(-v,v+1) for v in L))
    def lbound():
        u=1
        while u<=512:
            # approximate the center of the positive cone in endpoint coordinates
            for t in (u,2*u,3*u):
                s=max(max(map(abs,row)) for row in W)*t
                sg=1 if dot(C[0],W[0])>0 else -1
                z=tuple((sg*s*(i+k)+d//2)//d for i,j,k in C)
                if pd(lin(W,z)):return z
            u*=2
        raise ArithmeticError
    start=lbound()
    pos=(mag(lin(W,start)),start)
    for z in allz([3]*3):
        v=lin(W,z)
        if pd(v):pos=min(pos,(mag(v),z))
    anyv=min((mag(w),tuple(int(j==i) for j in range(3))) for i,w in enumerate(W))
    box1=box(anyv[0],3);box2=box(pos[0],1)
    for z in allz(box1):
        if any(z):anyv=min(anyv,(mag(lin(W,z)),z))
    for z in allz(box2):
        w=lin(W,z)
        if pd(w):pos=min(pos,(mag(w),z))
    def row(r,good):
        m,z=r;p=lin(B,z);g=gcd(*p);H=4*p[0]*p[2]-p[1]**2
        return [flog(F(m,16**n)),list(z),flog(g),flog(F(m,16**n*g)),int(H>0),int(H>0 and isqrt(H)**2==H),box(m,1 if good else 3)]
    return row(anyv,False),row(pos,True)
def run():
    with open('minima.jsonl','w') as out:
        for line in open('cert.jsonl'):
            n,J,b,V,D,R,B=json.loads(line)
            if b/(n//3-1)>.36 and b/(n//3-1)<.43:continue
            if n>669:continue
            for f in ('split','full'):
                H=R if f=='split' else D
                B2=B if H==R else shortest(lattice(V,H),n)[2]
                a,p=minima(n,B2)
                print(n,J,b,f,a,p,flush=True)
                print(json.dumps([n,J,b,f,B2,a,p]),file=out,flush=True)
if __name__=='__main__':run()
