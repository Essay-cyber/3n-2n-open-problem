"""Integer combinations satisfying prescribed local divisibility. Pure Python."""
from triple import F,lcm,gcd,v,height,check,flog
import json
primes=(5,7,17)
def load(n):
    return [(j,e,x) for j,e,x in map(json.loads,open('mom%d.jsonl'%n))]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sub(x,y,k):return [a-k*b for a,b in zip(x,y)]
def reduced(B):
    B=sorted((dot(x,x),x) for x in B)
    for _ in range(18):
        changed=False
        for i in range(1,len(B)):
            a,x=B[i]
            for j in range(i-1,-1,-1):
                b,y=B[j]
                k=dot(x,y)
                if abs(2*k)>b:
                    r=(2*k+b)//(2*b)
                    x=sub(x,y,r);changed=True
                    a+=r*(r*b-2*k)
            B[i]=a,x
        if not changed:break
        B.sort()
    return [x for a,x in B]
def solve(t,ps):
    E=lcm(*(e for k,e,x in t))
    V=[[y*(E//e) for y in x] for k,e,x in t]
    m=len(V);B=[[int(i==j) for j in range(m)] for i in range(m)]
    idx=1
    for p in ps:
        q=1
        for w in range(v(E,p)):
            for a in zip(*V):
                T=[dot(z,a)//q%p for z in B]
                if not any(T):continue
                i=min((j for j in range(m) if T[j]),key=lambda j:dot(B[j],B[j]))
                c=pow(T[i],-1,p)
                for j in range(m):
                    if i!=j and T[j]:
                        k=(T[j]*c+p//2)%p-p//2
                        B[j]=sub(B[j],B[i],k)
                B[i]=[p*x for x in B[i]]
                idx*=p
            q*=p
            B=reduced(B)
    return E,V,B,idx
def vec(E,V,z):return [F(dot(z,w),E) for w in zip(*V)]
def pos(F):
    a,b,c=F
    return a>0 and a*c>b*b
def results(n,m,ps):
    t=load(n)[:m];E,V,B,idx=solve(t,ps)
    options=[]
    for z in B:
        f=vec(E,V,z)
        if f[0]<0:z=[-x for x in z];f=[-x for x in f]
        if not pos(f):continue
        h=height(f,n)
        e=lcm(*(i.denominator for i in f))
        check(all(e%p!=0 for p in ps))
        options.append((h[-1],flog(max(map(abs,z))),z,flog(e),[v(e,p) for p in [2,3,5,7,17]],h[2]))
    if not options:
        print(n,m,ps,'no positive basis',flush=True);return
    y=min(options)
    print(n,m,ps,'positive',len(options),'logindex',flog(idx),'norm,coeff,E,orders,gcd',*y[:2],*y[3:],flush=True)
    return [n,m,ps,y]
if __name__=='__main__':
    with open('mix.jsonl','w') as fp:
        for m in [8,16,21]:
            for n in (225,282,447):
                y=results(n,m,primes)
                if y:print(json.dumps(y),file=fp,flush=True)
