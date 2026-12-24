"""Rational and integer certificate for conflicting low-degree tags."""
from math120 import *
from math import lcm,comb
base=(1000,443,557)
@lru_cache(None)
def AB(t):
    j,b,d=t
    h=j+b+d+1
    L=lcm(*range(1,h+1))
    A=B=0
    f=[9**d]
    for i in range(b+d):
        a=(10*i-9*b-d)*f[i]+(b+d-i+1)*(f[i-1] if i else 0)
        v,r=divmod(a,9*(i+1));check(not r);f.append(v)
    for i,x in enumerate(f):
        e=j+i+1
        A+=x*9**e*(L//e);B+=x*(L//e)
    check(A!=0 and B!=0)
    return A,B
def lost(z):
    z=abs(z);check(z>0)
    for i in range(2,193):
        while z%i==0:z//=i
    return z.bit_length() if z>=M//160 else 0
def cost(y,shift=0,K=320):
    # All lambda components in units of .001; x=p/M.
    def vec(z,t):return (*z,sum(z),z[0]+t,sum(z)+t)
    def label(z,t,x):
        j,b,d,h,j1,h1=(F(v,1000)//x for v in vec(z,t))
        if j==j1 and h==h1 and h==j+b+d+1:return j,b,d
    edge=F(21,10*K)
    cuts=sorted({F(v,1000*k) for v in (*vec(base,0),*vec(y,shift)) for k in range(1,2*K+1)
                  if edge<=F(v,1000*k)<=2}|{edge,F(2)})
    check(edge>F(1,160) and edge**2*M>3 and edge*M>1423 and K==320)
    width=F(0);errors=F(0);loss=0;cnt=0
    for a,b in zip(cuts,cuts[1:]):
        x=(a+b)/2
        u=label(base,0,x);v=label(y,shift,x)
        if u is None or v is None or u==v:continue
        A,B=AB(u);C,D=AB(v)
        z=A*D-B*C
        if not z:continue
        t=lost(A)+lost(C)+lost(z)
        err=max(F('1.95')*rt(b/M)[1],F('.00000004')*b)
        if b-a>err+(8+t*U2)/M:
            width+=b-a;errors+=err+F(8,M);loss+=t;cnt+=1
    gap=width-errors-loss*U2/M
    print(y,shift,cnt,down(width),up9(errors),loss,down(gap))
    return gap
def main():
    print('lambda, span in thousandths, bands, width, endpoint loss, bits, retained lower (rates x1e9)')
    for y,lim,nu in [((1018,400,618),'1.48','.29882'),((1038,431,607),'1.632','.31859')]:
        sig=F(lim)
        for k in [0,50,720]:
            c=cost(y,k)
            forced=c+F(nu)-F('.18')*(sig+U3/M)-F('.0144')*sig/ell
            print('transfer coefficient lower',down(forced))
    for scale in (F('.97'),F('.964')):
        c=cost(tuple(i*scale for i in base))
        # floor(scale M), and m=.964M lies in the range with 2(J+d)>n.
        check(2*F('1.557')*scale>3+F(12,M))
        V=F('.12524')+3*(1-scale)*L2
        height=F('.18')*(F('1.632')+U3/M)
        den=F('.0144')*F('1.632')/ell
        print('scale',scale,'product',down(c+V),'transfer',down(c+V-height-den),
              'gcd',down(c+V-height-2*den))
        if scale==F('.964'):
            check(c+V>F('.35853') and c+V-height-den>F('.03755') and c+V-height-2*den>F('.01032'))
            check(F('.92')-F('1.95')*rt(F('1.92')/M)[1]>2*(height+den)+U2/M)
    print('F120 CROSS PASS')
if __name__=='__main__':main()
