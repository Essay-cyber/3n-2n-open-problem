"""Uniform estimates in 64 rational subboxes. Requires F111 certify.py and analytic44.py."""
from certify import check,lo,hi,F,rt,up,dn,center,ent,two_carries
from functools import lru_cache
from itertools import product
MLOW=39000000
@lru_cache(None)
def lg(x):return lo(x),hi(x)
def lower(x):return lg(x)[0]
def upper(x):return lg(x)[1]
def interval(x,y,M):
    E=ent(y,True)
    j,u,d=x[0],x[1],y[2]
    v=10*j+9*u+d;r=j+u+d
    a,b=rt(v*v-36*j*r)
    l,h=18*j/(v+b),18*j/(v+a)
    check(F(1,20)<l<=h<F(19,20))
    P=E+j*upper(h)+u*upper(1-l)+d*upper(9-l)
    j,u,d=y[0],x[1],x[2]
    v=8*j+7*u-d;r=j+u+d
    a,b=rt(v*v+32*u*r)
    l,h=(v+a)/(16*r),(v+b)/(16*r)
    check(F(1,20)<l<=h<F(19,20))
    Q=E+j*upper(1+8*h)+u*upper(h)+d*upper(1-l)
    base=tuple((u+v)/2 for u,v in zip(x,y))
    g,num=two_carries(x,y,M,2400,base)
    t=(60+4*upper(2*M+1))/M
    splus=max(0,3-2*(x[0]+x[2])+F(5,M))
    sabs=max(splus,2*(y[0]+y[2])-3)
    rabs=max(3-3*(x[1]+x[2])+F(2,M),3*(y[1]+y[2])-3)
    c=max(P,Q)-g+splus*upper(3)-3*min(1,x[1]+x[2])*lower(2)+t
    dd=ent(x,False)-2*g-t
    top=E-2*g+rabs*upper(2)+sabs*upper(3)
    # Upper bound H-P+3(u+d-1)ln2 on each cell. Replace the P maximum by its value at 0.698.
    t=F('.698')
    j,u,d=y[0],y[1],x[2]
    v=8*j+7*u-d;r=j+u+d
    a,b=rt(v*v+32*u*r)
    l,h=(v+a)/(16*r),(v+b)/(16*r)
    check(F(1,20)<l<=h<F(19,20) and 8*l>1-t and 8<9-t)
    gap=j*upper((1+8*h)/t)+u*upper(8*h/(1-t))+d*upper(8*(1-l)/(9-t))-3*lower(2)
    gap+=(50+upper(M))/M
    return [c,dd-3*c,dd-4*c,top,g,num,gap,c+max(0,gap)]
def boxes(s=4):
    rad=F(1,1000);step=2*rad/s
    allrows=[]
    for i in product(range(s),repeat=3):
        x=tuple(a-rad+t*step for a,t in zip(center,i))
        y=tuple(a+step for a in x)
        allrows.append((interval(x,y,MLOW),i))
    print('cells',len(allrows))
    summary=[]
    for j,tip in enumerate(['C','d-3C','d-4C','d+','gamma','count','slope','C+slope']):
        find=max if j in (0,3,6,7) else min
        v,i=find((t[j],i) for t,i in allrows)
        print(tip,up(v) if find==max else dn(v) if j!=5 else v,i)
        summary.append(v)
    return summary
if __name__=='__main__':boxes()
