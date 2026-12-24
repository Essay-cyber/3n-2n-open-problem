"""Polynomial recurrence moments, exact integers. No use of the P sieve."""
from math import comb
def check(n):
    s,J,N=n//2000,18*n//100,(n+1)//2
    b=3**(2*N-n)
    den=2**n
    T=3**n
    Y=T//den+1
    A=den*Y-T
    lower=(T+2*den-1)//(2*den)
    Ap=lower+(A-lower)%(8**J*72**s)
    assert 2*den*Ap>=T and 4*den*Ap<=3*T
    h=(A-Ap)//(8**J*72**s)
    assert h!=0
    v=[0]*(s+1)
    for l in range(s+1):
        # c is 9^l times the polynomial expansion coefficient.
        c=sum(comb(N,i)*8**i*(-9)**(l-i)*comb(J+l-i-1,l-i) for i in range(l+1))
        for j in range(l+1):
            v[j]+=b*h*72**(s-l)*c*comb(l,j)*(-8)**(l-j)
    orig=comb(N,J)
    for j in range(s+1):
        assert orig+v[j]>0
        orig=orig*(N-J-j)//(J+j+1)
    assert sum(val*8**j for j,val in enumerate(v))==b*h*72**s
    assert b*T+8**J*sum(val*8**j for j,val in enumerate(v))==b*(Y*den-Ap)
    u=[0]+v+[0]
    defect=[(J+j)*u[j+1]-(N-J+1-j)*u[j] for j in range(s+2)]
    assert sum(x!=0 for x in defect)>=s+1
    # Common 8^(J-1) removed. Iteration converts powers to moments.
    w=[x*8**j for j,x in enumerate(defect)]
    for i in range(s):
        assert sum(w)==0
        w=[(J+j-1)*x for j,x in enumerate(w)]
    print('n J moments positive_changed defects next_nonzero',n,J,s,sum(x!=0 for x in v),sum(x!=0 for x in defect),int(sum(w)!=0))
for n in [2000,4001,10000,20001,40000,100000]:check(n)
print('block128 PASS')
