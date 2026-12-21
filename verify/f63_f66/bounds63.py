"""F63--F66. Uniform rational certificate using bounds58.price. Python 3.10+."""
from itertools import accumulate
from bounds58 import F, log, check, price, check_cost, M0, E, S, UNIT
k=256
MARGIN=2*k*E+(k*log(2)[1]+log(k+1)[1])/M0
LOG_L=3*log(F(3,4))[0]-F(2,M0)
def up(v): return (v*10**6).__ceil__()
def dn(v): return (v*10**6).__floor__()
def grid(sig):
    for l in range(472900,473200,20):
        lo=(1-2*F(l+20,UNIT))*log(3)[0]+3*log(F(3,4))[0]-F(20,M0)
        hi=(1-2*F(l,UNIT))*log(3)[1]+3*log(F(3,4))[1]+F(20,M0)
        prices=[price(k,i,sig,l,l+20) for i in range(1,k+1)]
        lower=list(accumulate((lo+F(z[0],S) for z in prices),initial=F(0)))
        upper=list(accumulate((hi+F(z[1],S) for z in prices),initial=F(0)))
        yield lo,lower,upper
def run():
    check_cost()
    cost=(k+1)*log(k+2)[1]/M0
    check(cost<F(4,10**7) and MARGIN<F(17921,10**6))
    print("All signed log bounds / M are in millionths, rounded outward.")
    for sig,rows in [
        (196400,[(153,28988),(154,27669),(156,24176),(160,17149),(165,8293),(169,1152)]),
        (219000,[(154,35385),(158,29389),(175,88)]),
        (240000,[(155,41043),(160,33159),(179,1390)])]:
        g=list(grid(sig))
        print("sigma",sig,"rank   seed   order k-l    order k/2    final")
        for l,c in rows:
            r=k-l
            check(0<=r<=k//2)
            seed=max(k*(E+log(3)[1]/M0)+p[k]/2 for b,_,p in g)
            left=max(p[l]-(2*l-k)*LOG_L+MARGIN for b,_,p in g)
            right=max(p[k//2]+MARGIN for b,_,p in g)
            upper=max(seed,left,right)+cost
            print(l+1,up(seed),up(left),up(right),up(upper))
            check(upper<-F(c,1000))
        if sig!=196400:continue
        print("tail, log covolume upper")
        for j,c in [(0,14433),(37,13899),(76,12178),(128,8782)]:
            bnd=max(sum(p[j:])+(k-j+1)*(2*k*E+k*log(2)[1]/M0) for _,_,p in g)
            print(j,up(bnd))
            check(bnd < -c)
        print("minimal Y: start, count, left, right, overall")
        for j,c in [(84,1002),(101,29137),(118,56194),(120,57977),(128,57977)]:
            v=max(p[k-j]-(k-2*j)*b+MARGIN for b,_,p in g)
            w=max(p[k]+MARGIN for b,_,p in g)
            print(j,k+1-j,up(v),up(w),up(max(v,w)))
            check(max(v,w)<-F(c,1000))
        print("F62 lower test repeated with pivot loss included: r, prefix lower bound")
        for j,c in [(37,28988),(76,56163)]:
            v=min(min(p[:j])-MARGIN for b,p,_ in g)
            print(j,dn(v))
            check(v > -F(c,1000))
        slope=max(p[128]-p[127] for _,_,p in g)
        print("max slope on left:",up(slope))
        check(slope < -F(116,1000))
        check(slope+2*MARGIN<0)
        first=max(p[150]-p[149] for _,_,p in g)
        weight=min(-p[k]/2-F(k,2)*log(4)[1]/M0 for _,_,p in g)
        print("rho150, excess lower:",up(first),dn(weight))
        check(first<-F(836,10**6) and first*M0+log(4)[1]<0)
        check(weight>F(2899793,100000))
        for j in [0,36,37,75,76,84,101,118,120,128,169,256]:
            print("p",j,dn(min(p[j] for _,p,_ in g)),up(max(p[j] for _,_,p in g)))
    n0=12*10**9
    d=5*log(3)[0]-13*log(F(3,2))[1]
    t=log(3)[0]/2-F(4,3)*log(F(3,2))[1]
    check(d>F(222,1000) and log(16)[1]+7*log(F(6*33,32))[1]<16)
    check(F(222,1000)*n0-16>2660000000)
    check((t-F(86,10000))*n0>log(4*(5+2*n0))[1]+F(2,3)*log(F(6*33,32))[1])
    check(t-F(86,10000)>F(1,n0))
    check(F(86,10000)*n0>100000000)
    print("Delta2 and period slope lower:",dn(d),dn(t))
    print("UNIFORM BOUNDS PASS")
if __name__=="__main__":run()

