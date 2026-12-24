"""Read only adjacent.jsonl. Check F109, without using search code or cached moments."""
from fractions import Fraction as F
import json
from math import comb, gcd, lcm
from pathlib import Path

def require(flag):
    if not flag:
        raise ValueError("F109 certificate rejected")

def beta(k,b):
    # integral of t^k (1-t)^b on [0,1]
    return F(1,(k+b+1)*comb(k+b,b))

def verify(row):
    n,J,b,a,c,w,p=row
    M=n//3-1
    require((J,b)==(838*M//1000,338*M//1000))
    N=M+J
    d=M-b
    x=F(3,2)**n
    L=F(3,4)**n
    raw=[]
    for i,q in enumerate([J,N+1,F((N+1)*(N+2),J+1)]):
        k=J-1+i
        mu=sum((-1)**s*comb(d,s)*9**(d-s)*beta(k+s,b) for s in range(d+1))
        nu=9**(J+i+d)*sum((-9)**s*comb(b,s)*beta(k+s,d) for s in range(b+1))
        raw.append([q*nu,q*x*(mu-nu)])
    u=lcm(*(v.denominator for pair in raw[:2] for v in pair))
    h=gcd(*(int(u*v) for pair in raw[:2] for v in pair))
    A=9*(N+1)
    C=10*J+9*b+d+10
    g=gcd(A,C)
    require(a*g==A and c*g==C)
    scale=F(u,h)
    rows=[[v*scale*(F(J+1,g) if i==2 else 1) for v in pair] for i,pair in enumerate(raw)]
    require(all(v.denominator==1 for pair in rows for v in pair))
    rows=[[int(v) for v in pair] for pair in rows]
    require(rows[2]==[c*y-a*z for z,y in zip(rows[0],rows[1])])
    D=abs(rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0])
    require(D>0 and len(p)==3 and len(w)==3 and min(w)>0)
    require(all(type(t) is int for t in w+p))
    terms=[(r*r,2*r*s,s*s) for r,s in rows]
    require([sum(t*v for t,v in zip(w,col)) for col in zip(*terms)]==[a*c*D*t for t in p])
    r,s,t=p
    require(r>0 and 4*r*t>s*s)
    sup=max((r*y+s)*y+t for y in [x,x+L])
    require(0<sup<1)
    k=sup.numerator.bit_length()-sup.denominator.bit_length()
    if sup<F(2)**k:
        k-=1
    require(F(2)**k<=sup<F(2)**(k+1))
    print(n, 'positive, integral, norm < 1; floor(log2 norm) =', k)
    return k

if __name__=='__main__':
    expected={225:-40,282:-48,447:-77,561:-92,669:-121}
    recs=[json.loads(line) for line in Path(__file__).with_name('adjacent.jsonl').read_text().splitlines()]
    cases=[r for r in recs if r[1]==838*(r[0]//3-1)//1000]
    require(len(cases)==len(expected))
    require({r[0]:verify(r) for r in cases}==expected)
    print("F109 INDEPENDENT BETA CHECK PASS")
