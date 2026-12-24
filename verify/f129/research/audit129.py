"""Check finite range endpoints, integer scaling, analytic endpoint and losses."""
from math120 import F,lo,hi,rt
from math import isqrt
from pathlib import Path
base=Path(__file__).resolve().parent
S=2**48
for fam,files in [('bands129',['sieve129','bands129_alt']),('span129',['span129','span129_alt'])]:
    data=[list(map(int,s.split())) for s in (base/(fam+'.txt')).read_text().splitlines()]
    a,g,n,b=data[0]
    assert n==len(data)-1 and b<2**44 and g<S//4
    rows=data[1:];R=C=0;last=S
    for l,u,d,e in rows:
        assert last>=u>l+e>0 and 10**8*e>=4*u and d*d*10000>=188**2*u*S
        assert a*l>1423*S
        R+=u-l-e;C+=d;last=l
    assert R-C//isqrt(b)-1>g and C<2**61 and R<S//4
    for name in files:
        log=(base/(name+'.log')).read_text().splitlines()
        assert log[0]=='sieve 4294967296 primes 203280221 powers 6948 lower 4503584224589914'
        assert log[-2].split()==['infinite','from',str(b),'analytic','floor',str(R-(C+isqrt(b)-1)//isqrt(b)),'target',str(g)]
        start=a;total=0
        for line in log[1:-2]:
            t=line.split()
            assert int(t[0])==start and int(t[1])>start and int(t[-1])==0
            assert t[8:10]==['minimum','units'] and int(t[10])>0
            assert int(t[3])>0 and int(t[5])>=int(t[3])
            start=int(t[1]);total+=int(t[3])
        assert start==b and log[-1].split()==['PASS',str(total),'blocks']
        print(name,'verified',total,'blocks',a,b)
# Worst error bounds for the simple 2-row method.
H=131072;T=10**23
sqrtT=isqrt(T)
assert sqrtT**2<=T and T>(H+1)**2
loss=F(4,10**8)*(1+hi(H))+F(376,100)*rt(F(H))[1]/sqrtT+hi(T)/sqrtT
assert loss/2+(100+10*hi(T+1))/T<F(3,10**7)
assert lo(F(3,2))-F(3,10)*hi(3)>F('.07')
assert 2*F('.0000003')*hi(2)<F(526412,10**12)
assert F(2,3)*(1+F('.472961'))*F('1.018')<1
for z in (F('.58073'),F('.58077')):
    print('log gap',float(lo(F(3,4)/z)))
print('barrier loss upper x1e12',int(loss*10**12/2)+1)
print('audit129 PASS')
