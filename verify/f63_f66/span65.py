"""Exact finite audits of the span identity in F65. Standard library only."""
from math import gcd,prod
from random import Random
from audit63 import check,multiply
def row_rank(rows):
    piv={}
    for r in rows:
        for j in range(len(r)):
            x=r[j]
            if not x:continue
            if j not in piv:
                piv[j]=r;break
            b=piv[j]
            r=tuple(b[j]*a-x*y for a,y in zip(r,b))
            g=gcd(*r)
            if g>1:r=tuple(z//g for z in r)
    return len(piv)
def sample(d,w):
    k=len(d)
    ds=[(0,1),(1,0),(1,-1),(2,1),(3,-2),(1,4)]
    rows=[];r=[k]*len(ds)
    for mask in range(1<<k):
        if prod(w[i] for i in range(k) if mask>>i&1)**2>prod(w):continue
        # Build F_I times the full space of forms of degree |I|.
        p=(1,);counts=[0]*len(ds)
        for i,x in enumerate(d):
            if not mask>>i&1:
                counts[x]+=1
                p=multiply(p,ds[x])
        r=[min(a,b) for a,b in zip(r,counts)]
        h=mask.bit_count()
        rows.extend((0,)*i+p+(0,)*(h-i) for i in range(h+1))
    check(sum(x>0 for x in r)<=1 and sum(r)<=(k+1)//2)
    check(row_rank(rows)==k+1-sum(r))
    return sum(r),len(rows)
if __name__=='__main__':
    rnd=Random(282021)
    n=partial=full=total=0
    for k in range(2,11):
        for case in range(45):
            d=[rnd.randrange(case%6+1) for _ in range(k)]
            w=[rnd.randrange(1,9) for _ in range(k)] if case%5 else [1]*k
            r,v=sample(d,w)
            n+=1; total+=v
            if r:partial+=1
            else:full+=1
    print("families, columns-as-rows, full, proper:",n,total,full,partial)
    print('SPAN CHECKS PASS')


