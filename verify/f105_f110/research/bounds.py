"""Rational enclosures. Printed pairs are integer multiples of 1e-9."""
from rates import I,F,lg,sq,ln2,ck
def peaks(j,b):
    d=1-b;z=10*j+9*b+d;A=j+1;w=sq(z*z-36*j*A)
    u=(z-w)/(2*A);v=(z+w)/(2*A)
    return [(t,j*lg(t)+b*lg(s*(1-t))+d*lg(9-t)) for t,s in [(u,1),(v,-1)]]
def mainrate(b,T=False):
    c=I(F(324,35) if T else 15)
    r=(sq(c)-3)*(sq(c)-3)
    (u,lo),(v,hi)=peaks(2*b,b)
    if T:
        D=(5+(4+8*b)*lg(3)+lg(5)+2*b*lg(7)+2*lg(17))/3
    else:D=(8+(4+2*b)*lg(3)+2*(1-b)*lg(35)+4*b*lg(17))/3
    L=2*(1+2*b)/(3*ln2);loss=(2-4*(1+b)/3)*lg(3)
    phi=-2*b*lg(9*c)-(1-b)*lg(9*r)-b*lg(8*(c-1)+r)
    g=D+L+loss-4+phi/3
    return dict(D=D,L=L,loss=loss,phi=phi,high=g+2*hi/3,low=g+2*(lo+3)/3,diff=hi-lo-3,
        prime17=(2 if T else 4*b)*lg(17)/3)
def derivative(b):
    (u,_),(v,_)=peaks(2*b,b)
    r=(sq(I(15))-3)*(sq(I(15))-3)
    slope=(2*lg(3)-2*lg(35)+4*lg(17)+4/ln2-4*lg(3)-2*lg(135)+lg(9*r)-lg(112+r))/3
    return [(slope+2*lg(t*t*s*(1-t)/(9-t))/3).show() for t,s in [(u,1),(v,-1)]]
def rates(j,b,k=30000):
    # Compute g via inner disjoint intervals on which C=2. Tail <= r/(k+1).
    d=1-b;r=j+1
    E=r*lg(r)-j*lg(j)-b*lg(b)-d*lg(d)
    (u,lo),(v,hi)=peaks(I(j),I(b))
    w=(j,b,d);n=10**15;g=0
    for i in range(2,k+1):
        y=[int(i*a/r) for a in w]
        if sum(y)==i-2:
            L=r/i-max(a/(h+1) for a,h in zip(w,y))
            g+=max(0,int(n*L))
    gg=I(F(g,n),F(g+k,n)+r/(k+1))
    delta=(E-2*gg/ln2)/3
    c=(1-2*(j+d)/3)*lg(3)
    ck(c.a>=0)
    R=delta/2;D=delta+c;rho=D+lg(F(3,4))
    h=I(max(lo.a+3,hi.a),max(lo.b+3,hi.b))
    gov=2*((E-gg/ln2+h)/3+c-2)
    return dict(g=gg,gap=hi-lo-3,B=gov,D=D,R=R,rho=rho,obstruction=rho-R,unique=4*rho-3*R)
def out(z):
    print(' '.join(str(k)+'='+str(t.show()) for k,t in z.items()))
if __name__=='__main__':
    for t in (True,False):out(mainrate(I('0.473'),t))
    for b in ('0.35','0.49','0.382'):
        print(b,derivative(I(b)))
        out(mainrate(I(b)))
    l=F('0.38');r=F('0.39')
    for i in range(26):
        mid=(l+r)/2;q=mainrate(I(mid))['diff']
        if q.b<0:l=mid
        else:ck(q.a>0);r=mid
    print('optimum',I(l,r).show());out(mainrate(I(l,r)))
    for j,b in [('0.946','0.473'),('0.764','0.382'),('0.838','0.338'),('0.83816','0.33816')]:
        print(j,b);out(rates(F(j),F(b)))
    print('BOUNDS PASS')
