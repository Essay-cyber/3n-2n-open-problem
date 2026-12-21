"""Exact comparison of merged and product lattices. No external modules."""
from itertools import product
from functools import lru_cache
from math import comb,prod
from audit50 import kernel
from period50 import need,index,primes
def lin(a,b,u):
    return [x-u*y for x,y in zip(a,b)]
def reduce_rows(src):
    R=list(map(list,src));n=len(R[0])
    for i in range(n):
        while True:
            j=min((j for j in range(i,len(R)) if R[j][i]),key=lambda j:abs(R[j][i]))
            R[i],R[j]=R[j],R[i]
            if R[i][i]<0:R[i]=[-x for x in R[i]]
            for j in range(len(R)):
                if j!=i and R[j][i]:R[j]=lin(R[j],R[i],R[j][i]//R[i][i])
            if all(r[i]==0 for r in R[i+1:]):break
    need(not any(any(z) for z in R[n:]))
    return R[:n]
def index_rows(src):
    return prod(a[i] for i,a in enumerate(reduce_rows(src)))
def ev(a,w):
    return sum(v*w**i for i,v in enumerate(a))
@lru_cache(None)
def triple(J,B,D,s):
    m=B+D+1;A=J+D
    L=[]
    for row in kernel(J,B,D,s):
        def co(t,k):return (-1)**k*sum(x*comb(t+i,k) for i,x in enumerate(row))
        q=[co(0,i) for i in range(len(row))]
        z=[co(m,i) for i in range(J+B+D+s+1)]
        need(not any(z[D+1:A]))
        L.append((q,[-x for x in z[A:]]))
    return L
def convolution(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def transform(a,H):
    # Solve vH=a. Its integrality is independently checked here.
    v=[]
    for i,h in enumerate(H):
        need(a[i]%h[i]==0)
        v.append(a[i]//h[i]);a=lin(a,h,v[-1])
    need(not any(a))
    return v
def hull(U,k,budget,w,ordered=False):
    picks=list(product(range(2),repeat=k)) if ordered else [tuple([0]*(k-i)+[1]*i) for i in range(k+1)]
    tests=list(product(range(2),repeat=k))
    vals=[[0]*(len(picks)*(budget+1)) for _ in range(k+1)]
    mat={}
    for a,pick in enumerate(picks):
        for test in tests:
            v=[1]
            for i,j in zip(pick,test):v=convolution(v,U[i][j])
            g=sum(test)
            for d in range(budget+1):
                c=a*(budget+1)+d
                vals[g][c]+=ev(v,w)*w**d
                for i,x in enumerate(v):
                    if x:mat.setdefault((test if ordered else g,d+i),[0]*len(vals[0]))[c]+=x
    H=reduce_rows(mat.values())
    B=[transform(b,H) for b in vals]
    return index_rows(zip(*B))
def case(J,B,D,t,k,w,ordered):
    budget=k*t
    cap=D
    need(cap<min(J,B+1) and t<cap)
    L=[];ids=[]
    for u in range(cap+1):
        T=(J-u,B-u,D+u,1+2*u)
        A=reduce_rows(([ev(q,w),ev(e,w)] for q,e in triple(*T)))
        L.append(A);ids.append(index(*T))
        need(index_rows(A)==ids[-1])
    need(ids[-1]==1)
    rows=[]
    for perm in product(range(min(cap,budget)+1),repeat=k):
        if sum(perm)>budget or list(perm)!=sorted(perm):continue
        for factors in product(*(L[u] for u in perm)):
            row=[1]
            for b in factors:row=convolution(row,b)
            rows.append(row)
    gamma=index_rows(rows)
    U=triple(J,B,D,1)
    sym=hull(U,k,budget,w)
    full=hull(U,k,budget,w,True) if ordered else gamma
    need(gamma%full==0 and full%sym==0)
    for p in primes(J+B+D):
        if ids[0]%(p*p):need((gamma//sym)%p!=0)
        if ids[0]%p==0 and ids[0]%(p*p):
            d=next(i for i,x in enumerate(ids) if x%p)
            r=max(0,k-budget//d)
            value=p**(r*(r+1)//2)
            need(sym%value==0 and (sym//value)%p!=0)
    return ids,gamma,full,sym
def main():
    n=ordn=diff=diff2=0;ex=[]
    for D in range(2,6):
        for B in range(D,D+3):
            for J in range(D+1,D+5):
                for w in (2,9):
                    for k,t in [(2,1),(3,1),(2,2)]:
                        if t>=D:continue
                        o=(k==2 or D==2)
                        ids,g,f,s=case(J,B,D,t,k,w,o)
                        n+=1;ordn+=o
                        if s!=g:diff+=1
                        if o and f!=g:diff2+=1
                        if o and (g!=f or f!=s) and len(ex)<4:ex.append((J,B,D,t,k,w,ids,g,f,s))
    print("tests, ordered, sym-strict, ordered-strict",n,ordn,diff,diff2)
    for e in ex:print("sample",e)
    print("HULL PASS")
if __name__=='__main__':main()
