"""F67--F70. Uniform inequalities. Standard library, Python >=3.10."""
from bounds50 import F, M0, log, rt, check
s=F(1964,10000)
bl,bh=F(4729,10000),F(4732,10000)
eps=F(211,10**7)
def up(r):return (10**9*r).__ceil__()
def dn(r):return (10**9*r).__floor__()
def step(i,b):
    # j/M before the cap, with error <= 130/M0
    j=(F(256,i)-1)*s/2
    a=1-b-s-j
    v=b-s-2*j
    w=(4*b-1-s-4*j)/3
    u=1-s-2*j
    if i<=58:
        check(a < -F(150,M0))
        return 'cap',0,0
    check(a>F(150,M0) and u>F(300,M0))
    if i<=106:
        check(v<-F(300,M0))
        return 'U',u,1
    if i<=152:
        check(v>F(300,M0) and w-v>F(500,M0))
        return 'VB',u+v,2
    check(w>F(300,M0) and v-w>F(500,M0))
    return 'VN',u+w,2
def bound(i,upper=True):
    b=bl if upper else bh
    tag,g,z=step(i,b)
    k=int(upper)
    val=(1-2*b)*log(3)[k]+3*log(F(3,4))[k]+g
    return val+(1 if upper else -1)*(2*z*eps+F(700,M0))
if __name__=='__main__':
    check(max(F(94,100)*rt(F(2,M0))[1],F(4,10**8))<eps)
    check(F(4,3)<2*log(3)[0])
    check(3*s>1-bl and 1-bl-s<F(1,3))
    check(2*(1-bl-s)-bl-1<0 and 2*(1-bl-s)-bl<s)
    check(3*(bl+s)>2*bh+1 and 2*bl+s>1+F(2,M0))
    check(3*log(F(3,2))[1]+F(5,M0)*log(F(3,2))[1]<F(12164,10000))
    for b in [bl,bh]:
        z=[step(i,b) for i in range(1,257)]
        print("beta",b,[(tag,sum(c==tag for c,x,k in z)) for tag in ['cap','U','VB','VN']])
        check(sum(y[2] for y in z)==348)
    print("i, lower and upper log rho_i / M (units 1e-9)")
    for i in (1,58,59,62,63,106,107,149,150,151,152,153,256):
        print(i,dn(bound(i,False)),up(bound(i)))
    check(all(bound(i,False)>bound(i-1) for i in range(59,257)))
    check(bound(150)<-F(895,10**6) and bound(151,False)>F(301,10**5))
    check(bound(62)<-F(614,1000))
    ps=sum(bound(i) for i in range(1,257))
    print('upper log product',up(ps))
    check(ps < -F(5800635,10**5))
    check(bound(150)+2*F(447,10**6)+log(2)[1]/M0<0)
    w=-ps/2-256*(F(2,10**5)+log(2)[1]/M0)
    print('lower excess',dn(w))
    check(w>F(2899793,10**5))
    check(2*F(614,1000)-F(12164,10000)>log(16)[1]/M0)
    print('UNIFORM PASS')


    def sat(i,upper):
        b=bh if upper else bl
        tag,g,z=step(i,b)
        return 3*log(F(3,4))[int(upper)]+g+(1 if upper else -1)*(2*z*eps+F(700,M0))
    r=sat(167,True); t=sat(168,False)
    print('sat 167 upper / 168 lower',up(r),dn(t))
    check(r < -F(1675,10**6) and t>F(742,10**6))
    check(-r>F(167,10**5)+log(2)[1]/M0)
    check(sat(59,True)<-F(71,100))
    check(bound(62)+F(614,1000)<0)
    print("ALL UNIFORM CHECKS PASS")
    # F65 eq (11), including the rounding budget
    k=256
    eta=(k+1)*log(k+2)[1]/M0
    margin=2*k*F(35,10**6)+(k*log(2)[1]+log(k+1)[1])/M0
    seed=ps/2+k*(F(35,10**6)+log(3)[1]/M0)
    ell=3*log(F(3,4))[0]-F(2,M0)
    mid=sum(bound(i) for i in range(1,129))+margin
    for l,c in [(153,28994),(169,1158)]:
        left=sum(bound(i) for i in range(1,l+1))-(2*l-k)*ell+margin
        out=max(seed,mid,left)+eta
        print('F65 updated rank, upper log norm',l+1,up(out))
        check(out<-F(c,1000))
    print('FINAL PASS')
