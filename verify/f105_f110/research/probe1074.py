"""One full rational check for the third 17-adic sequence, s=1."""
from lift2 import *
w=17;b=8*w;d=13*w;n=3*(b+d+1)
T=[build(poles,(1,1,1,-2),2*b-1,b+k,d) for k in (0,1)]
for Z,e0 in zip(T+[[6*x+y for x,y in zip(*T)]],[546,546,545]):
    E=lcm(*(q.denominator for q in Z))
    k=v(E,17);h=height(Z,n)
    check(k==e0 and h[6])
    print(n,k,col((0,E,[int(q*E) for q in Z]),17),h[6:8],flush=True)
print("PROBE PASS")