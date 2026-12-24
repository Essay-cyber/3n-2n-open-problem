"""All critical inequalities use integer or directed rational arithmetic."""
from math120 import *
from pathlib import Path
from math import isqrt
import sys
S=1<<48
def ceildiv(x,y):return (x+y-1)//y
def ceil(x):return -floor(-x)
def build(y,b,goal,start,cut,write,c=F(1),out='bands129.txt'):
    span=c>1
    j=F(3,2)/c-1+b if span else 2*b; d=1-b; r=1+j
    V=10*j+9*b+d;W=8*j+8*b-1
    v0,v1=rt(V*V-36*j*r);w0,w1=rt(W*W+32*b*r)
    l,u=18*j/(V+v1),18*j/(V+v0)
    a,t=(W+w0)/(16*r),(W+w1)/(16*r)
    assert F(1,20)<l<=u<F(19,20) and F(1,20)<a<=t<F(19,20)
    for dj in [j-F(2,start),j+F(2,start)]:
        for db in [b-F(1,start),b]:
            for dd in [d-F(1,start),d]:
                for q,sg in [(F(1,20),1),(F(19,20),-1)]:
                    assert sg*(dj/q-db/(1-q)-dd/(9-q))>0
                    assert sg*(8*dj/(1+8*q)+db/q-dd/(1-q))>0
    ent=r*hi(r)-sum(x*lo(x) for x in (j,b,d))
    P=ent+j*hi(u)+b*hi(1-l)+d*hi(9-l)
    Q=ent+b*hi(t)+d*hi(1-a)+j*hi(1+8*t)
    extra=hi(3)*max(0,1-2*(j+d)*c/3)+(80+2*hi(6*start+1))*c/(3*start)
    p=c*(L2-(P-goal)/3)-extra
    q=(c*(L2-(Q-goal)/3) if span else lo(F(3,2)/y)-(Q-goal)/3)-extra
    print('c',c,'j',j,'base',str(y),'b',str(b),'goal',str(goal),'start',start,'cut',cut)
    print('two margins x1e12 floored',floor(p*10**12),floor(q*10**12))
    assert p>0 and q>0 and 2*(j+d)*c<=3
    rows=[];prev=S
    den=lcm(j.denominator,b.denominator);w=int(b*den)
    par=(int(j*den),w,den-w);r0=sum(par)
    for k in range(2,cut+1):
        f=tuple(x*k//r0+1 for x in par)
        if sum(f)!=k+1:continue
        left=max(ceildiv((x*start+(2*den if span and idx==0 else 0))*S,den*z*start) for idx,(x,z) in enumerate(zip(par,f)))
        right=(r0*start-3*den)*S//(start*den*k)
        if left>=right:continue
        assert left*(k+1)*den>=S*r0 and left*start>1423*S and right<=prev
        prev=left
        d1=isqrt((188**2*right*S)//10000)+1
        e1=ceildiv(4*right,10**8)
        assert 10000*d1*d1>=188**2*right*S
        if right-left>e1:rows.append((left,right,d1,e1))
    R=sum(u-l-e for l,u,d,e in rows)
    C=sum(d for l,u,d,e in rows)
    goal0=ceil(goal*S)
    print('intervals',len(rows),'net widths x1e12',R*10**12//S)
    assert R>goal0
    stop=(C//(R-goal0)+1)**2
    assert (R-goal0)*isqrt(stop)>C
    print('analytic valid from W',stop)
    if write:
        s=f'{start} {goal0} {len(rows)} {stop}\n'+''.join('%d %d %d %d\n'%r for r in rows)
        Path(__file__).with_name(out).write_text(s,encoding='ascii')
    return stop
if __name__=='__main__':
    build(F('.58073'),F('.47295589'),F('.23437485'),715827916,12500,True)
    build(None,F('.43231'),F('.204017'),floor(H*F('1.19984')/3),11000,True,F('1.19984'),'span129.txt')

    for y,b,g,k,B in [('.58074','.47294996','.2344026',14000,22*10**12),
                     ('.58076','.47293810','.2344581',40000,48*10**13),
                     ('.58077','.472932165','.23448556',310000,48*10**16)]:
        assert build(F(y),F(b),F(g),10**12,k,False)<=B
    print('bands129 PASS')
