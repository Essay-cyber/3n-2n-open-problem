"""Four-pole valuation checks, including a full 3-adic ray and a joint example."""
from math import comb
from height import check
from localtop import calc,leading,pair
from audit import moments,prefix
def top3(b,d):
    if not leading(3,b,d):return 0
    M=b+d;N=2*b+M+1
    W=1
    while W*3<=N:W*=3
    def V(i):
        A=0
        for j in range(1,N//W+1):
            t=j*W-(2*b+d+i)
            if 0<=t<=b:A+=(-1)**(t+d)*leading(3,t,b-t)*j
        return A%3
    x,y,z=map(V,(-1,0,1))
    return (2*x*y-2*(M+2)*(x*z+y*y))%3
def seventeen(b,d):
    h=9*pow(8,-1,17)%17
    u,w=prefix(17,b,d,h)
    check((u,w)==pair(17,b,d+1,h))
    c=((d+1)*u-w)%17;e=-(b+d+2)*u%17
    x,y,z=[moments(17,b,d,i,0,0) for i in (-1,0,1)]
    def f(i,j):
        return (c*(x[i]*y[j]+y[i]*x[j])+e*(z[i]*x[j]+x[i]*z[j]+2*y[i]*y[j]))%17
    return u,w, (f(0,0),f(0,1),f(1,1))
if __name__=='__main__':
    check(4729*4287<=10000*2028<=4732*4287)
    print('base residues',comb(4287,2028)%3,comb(2028,246)%3)
    check(comb(4287,2028)%3 and comb(2028,246)%3)
    for j in range(1,51):
        t=3**j
        check(top3(2028*t,2259*t)!=0)
    b=2028*3**15;d=2259*3**15
    M=b+d;N=M+2*b+1
    print('n,M,b,d,N',3*(M+1),M,b,d,N)
    for p,v in [(3,4*M+2*b),(17,4*b-2)]:
        k=0
        while p**(k+1)<=N:k+=1
        print(p,k,v+2*k)
    u,w,t=seventeen(b,d)
    print('3 top of P',top3(b,d),'17 sums and top',u,w,t)
    check(all(t) and t==calc(17,b,d))
    print('FOUR VALUATIONS PASS')
