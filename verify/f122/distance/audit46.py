"""Independent numerical audit. The directed proofs are check46.py and check49.py.
Uses direct base-10 evaluations, a different expression for the roots, and direct endpoint tests.
"""
from decimal import Decimal as D, getcontext
from pathlib import Path
from fractions import Fraction as F
import json
getcontext().prec=65
def insist(test):
    if not test: raise ArithmeticError("audit failed")
log2=D(2).ln()
log3=D(3).ln()
s=D(10)**9
v=D(10)**15
def get(x):return D(x.numerator)/D(x.denominator)
def recompute(group,J,B,C):
    H,K=(134217828,400) if group=='a' else (12000000000,1300)
    x=[F(J,10**9),F(B,10**9),F(10**9-B,10**9)]
    r=sum(x)
    c=C/s
    scale=D(H)*c/3
    g=0
    for k in range(2,K+1):
        peak=r/k
        f=[a//peak for a in x]
        if sum(f)!=k-2:continue
        left=max(a/(1+i) for a,i in zip(x,f))
        loss=max(D('1.95')*(get(peak)/scale).sqrt(),D('0.00000004')*get(peak))
        g+=max(0,get(peak-left)-loss-D(3)/k/scale)
    j,b,d=map(get,x)
    R=j+b+d
    E=sum(y*(R/y).ln() for y in (j,b,d))
    # Solve the stationary equations by bisection.
    def peak(derivative):
        l=D(0);u=D(1)
        for _ in range(168):
            t=(l+u)/2
            if derivative(t)>0:l=t
            else:u=t
        return (l+u)/2
    f=peak(lambda t:j/t-b/(1-t)-d/(9-t))
    h=peak(lambda t:b/t-d/(1-t)+8*j/(1+8*t))
    P=E+j*f.ln()+b*(1-f).ln()+d*(9-f).ln()
    Q=E+b*h.ln()+d*(1-h).ln()+j*(1+8*h).ln()
    err=60+2*D(2*H+1).ln()
    def normalized(V):
        return ((V-g)*scale+log3*max(0,D(H)-2*(j+d)*scale)+err)/(D(H)*log2)
    return normalized(P),normalized(Q),g
def crosscheck():
    here=Path(__file__).parent
    j=json.loads((here/'params46.json').read_text('utf8'))
    lines=(here/'check46.log').read_text('utf8').splitlines()
    values=[]
    for line in lines:
        if line[0].isdigit():values.append([int(t)/v for t in line.split()[3:6]])
        if line.startswith('step '):values.append([int(t)/v for t in line.split()[4:7]])
        if line.startswith('ternary '):values.append([int(t)/v for t in line.split()[3:6]])
    inputs=[(g,*r[:3]) for g in ('a','b') for r in j[g]]
    inputs.extend((g,x,y,c) for g,z,x,y,c,t in j['single'])
    inputs.extend([(g,w,w,1500000000) for g,w in [('a',381120000),('b',380780000)]])
    insist(len(inputs)==len(values)==49)
    discrepancy=D(0)
    for z,(p,a,g) in zip(inputs,values):
        y,w,h=recompute(*z)
        insist(p>=y and a>=w and h>=g)
        discrepancy=max(discrepancy,p-y,a-w,h-g)
    insist(discrepancy<D('1e-10'))
    print('decimal comparisons',len(inputs),'max deviation',format(discrepancy,'.5E'))
def divisors():
    # Test the support implication directly on actual residue coefficients for 12 primes.
    from math import comb
    n=0
    for p in (3,5,7,11,13,17,19,23,29,31,37,41):
        for e in range(p):
            for f in range(0,p,2):
                for g in range(0,p,3):
                    for s1 in (0,1,2,3,4,5):
                        if e+f+g<p or s1>e or e+s1>=p or f+s1>=p or g<s1 or e+f+g<p+s1-1:continue
                        good=False
                        for l in range(e+1):
                            if ((f+l)%p+g+1)<p:continue
                            z=sum((-1)**i*(i+1)*comb(e,l-i) for i in range(min(s1,l)+1))
                            if z%p:good=True;break
                        insist(good);n+=1
    print('residue support cases',n)
if __name__=='__main__':
    crosscheck()
    divisors()
    print('AUDIT PASS')
