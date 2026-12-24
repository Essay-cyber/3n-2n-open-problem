from mix import *
def scale(n,t):
    out=[]
    for j,e,(p,q,r) in t:
        u=[F(r,e*9**n),F(2*(q-r),e*6**n),F(p-2*q+r,e*4**n)]
        a=lcm(*(x.denominator for x in u))
        out.append((j,a,[int(x*a) for x in u]))
    return out
def run(n,m,ps):
    t=load(n)[:m];t1=scale(n,t)
    E,V,B,idx=solve(t1,ps)
    L=lcm(*(e for k,e,x in t))
    W=[[y*(L//e) for y in x] for k,e,x in t]
    choices=[]
    for z in B:
        x=vec(E,V,z);f=vec(L,W,z)
        if f[0]<0:z=[-x for x in z];f=[-x for x in f]
        if not pos(f):continue
        h=height(f,n)
        e=lcm(*(i.denominator for i in x))
        check(all(e%p!=0 for p in ps))
        a=lcm(*(i.denominator for i in f))
        choices.append((h[-1],flog(max(map(abs,z))),z,flog(e),[v(e,p) for p in [2,3,5,7,17]],flog(a),[v(a,p) for p in [2,3,5,7,17]]))
    if not choices:
        print(n,m,ps,'none',sum(not any(vec(L,W,z)) for z in B),flush=True);return
    y=min(choices)
    print(n,m,ps,'positive',len(choices),'logindex',flog(idx),'norm,coeff,E,orders',*y[:2],*y[3:],flush=True)
    return [n,m,ps,y]
if __name__=='__main__':
    with open('deep.jsonl','w') as fp:
        for ps in [(5,7,17,2),(5,7,17,2,3)]:
            for m in [12,16]:
                for n in (225,282,447):
                    y=run(n,m,ps)
                    if y:print(json.dumps(y),file=fp,flush=True)
