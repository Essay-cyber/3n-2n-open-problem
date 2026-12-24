"""F124. Explicit inequalities: Python 3.10+, integer and rational arithmetic."""
from math120 import F,rt,lo,hi,check,floor,H
from math import gcd
X,Y=rt(F(89))
def span(x):return (x,x)
def add(v,w):return v[0]+w[0],v[1]+w[1]
def mul(v,w):
    z=[a*b for a in v for b in w]
    return min(z),max(z)
def inv(v):
    check(v[0]*v[1]>0)
    return F(1)/v[1],F(1)/v[0]
def times(a,v):return mul(span(F(a)),v)
def tr(v,x):return add(v,span(F(x)))
def show(v):return (floor(v[0]*10**8),-floor(-v[1]*10**8))
def coef(m,sig):
    j,b,d=[F(t*m%18,18) for t in (5,2,4)]
    root=times(F(1,11),tr(times(sig*3,(X,Y)),36))
    slope=times(F(sig,3),(X,Y))
    p=mul(mul(root,tr(times(-1,root),1)),tr(times(-1,root),9))
    r=tr(mul(root,tr(times(2-j-b-d,root),10*j+9*b+d-10)),-9*j)
    V=times(-1,mul(p,inv(slope)))
    C=times(-1,mul(add(times(F(11,18),V),r),inv(slope)))
    B=F(18,5)*(1-j-b-d+F(11,5)*j)
    check(abs(B)<12)
    return add(times(F(11,5),C),times(B,root))
def moment():
    check(F(2,18)-F(1,H)>F('.11') and F(4,18)-F(1,H)>F('.22'))
    check(F(5,18)-F(2,H)>F('.22'))
    check(8*F('.11')>F(1,43) and 8*F('.22')/81+F('.11')/64>F(1,43))
    A=F(11,18)
    check(43+F(324**2,H)<44)
    check((A*44+261)/3<96)
    check(8*(3*43**2+F(96**4,H**2))<45000)
    check((A*45000+261*44+2*(144*96+72*44))/3<25000)
    check((A*25000+261*96+46*44+72*96+17*44)/3<17000)
    check((A*17000+46*96+2*44)/3<5000)
    check(F(11,5)*5000+13*96+48*9+1<15000)
    check(F(12)/(1-F(18,5*H))<13 and F(12*18,5)/(1-F(18,5*H))<48)
    check(hi(100*H*H)<F('.00947')*H)
    print('n mod 18 : lower-saddle coefficient, upper-saddle coefficient [1e-8]')
    for m in range(18):
        v=coef(m,-1);w=coef(m,1)
        print(m,show(v),show(w))
        for z,l,r in [(v,'.27','2.74'),(w,'1.97','26')]:
            check(z[0]*z[1]>0 and min(map(abs,z))-F(15000,H)>F(l))
            check(max(map(abs,z))+F(15000,H)<F(r))
    print('moment constants PASS')
RIGHT=[2,5,1,4,3,3,56,3,3,4,1,5,2,10,1,6,6,6,1,10]
LEFT=RIGHT[-6:]+RIGHT[:-6]
def mat(ds):
    a,b,c,d=1,0,0,1
    for m in ds:a,b,c,d=b,a+m*b,d,c+m*d
    return a,b,c,d
def period():
    for ds,u,v in [(LEFT,-24,26),(RIGHT,-26,F('2.74'))]:
        a,b,c,d=mat(ds);print('matrix',a,b,c,d)
        check(a*d-b*c==1 and a+d==1000004000002)
        # x=(u+3*sqrt(89))/5 solves c*x^2+(d-a)*x-b=0.
        check(c*(u*u+9*89)+(d-a)*5*u-25*b==0 and 6*c*u+15*(d-a)==0)
        check(500001**2-89*53000**2==1 and 4*500001**2-2==a+d)
        l,r=(u+3*X)/5-v/H,(u+3*Y)/5+v/H
        for k in (6,7):
            a,b,c,d=mat(ds[:k])
            x,y=sorted((F(b,d),F(a+b,c+d)))
            if k==6:check(x<l<r<y)
            print('cylinder',k,x,y,'included',x<l<r<y)
    g0=2*lo(500001+53000*X);g1=2*hi(500001+53000*Y)
    print('ln Lambda',show((g0,g1)),'digits per ln n',show((10/g1,10/g0)))
    check(F(1,4)*F('2.74')<1)
    check(6000**2>=100*115**2*26 and 4*F('.27')>1)
    check(hi(24)+hi(H)/2<F('.000001')*H)
    print('period constants PASS')
def arithmetic():
    N=F(11,18)*H-3
    check(N>F('.61')*H and rt(N)[0]>1423)
    check(F('.94')/rt(rt(N)[0])[0]<F('.005'))
    check(F('1.95')/rt(rt(N)[0])[0]<F('.011'))
    cap=F('1.005')*hi(2)+F('.016')*2/lo(N)
    check(cap<F('.70') and 2*F('.49335')*hi(H)/(lo(H)+lo(F('.61')))<F('1.011'))
    check(F('.30')*4-F('1.011')>F('.18'))
    print('reciprocal sum upper (1e-8)',-floor(-cap*10**8))
    # Projective evaluation at the exact center x_n
    z,Z=F('.177513312252'),F('.177513312253')
    e,E=F('.633232590722'),F('.633232590723')
    g,G=F('.0699416461'),F('.072156438')
    err=F('1.5e-7')
    check((100+10*hi(H))/H<err and 1290**3<H)
    lower=z-G-err-F('.000047')
    upper=Z-g+err+hi(12)/H
    check(lower>F('.10530') and upper<F('.107572'))
    check(e-Z-G-2*err-hi(12)/H-F(3,1290)>F('.3812'))
    check(E-z-g+2*err<F('.3858'))
    check(E-2*g+err<F('.49335'))
    check(hi(8*H)+4*hi(3)<F('.000001')*H)
    check(F('.3812')-F('.107572')==F('.273628'))
    print('universal window (1e-8)',show((lower,upper)))
def marks():
    L=F('.6836710743')-hi(F(3,2));U=F('.6836710744')-lo(F(3,2))
    err=(40+2*hi(H)+hi(50))/H
    check(L-err>F('.278205') and U+err<F('.278207'))
    check((36-3*Y)/5-F(40,H)>F('1.53') and (36-3*X)/5+F(40,H)<F('1.55'))
    check((36+3*X)/5-F(900,H)>F('12.85') and (36+3*Y)/5+F(900,H)<F('12.87'))
    check(F('.45')/12>F('.03') and F('.55')/10<F('.06'))
    check(F('.278207')<lo(F(4,3)))
    check(F('.26185')*hi(3)<lo(F(4,3)))
    check(F('.26185')*hi(2)<F('.278205'))
    check(F('.202')*hi(3)<F('.278205')*(1-F('.202')))
    check(F('.202')*hi(2)<lo(F(4,3)))
    check(F('.01385')*hi(F(3,2))+(1+F('.01385'))*F('.278207')<lo(F(4,3)))
    check(F('.2532')*hi(3)<F('.278205'))
    print('marked convergent thresholds PASS')
def panels():
    from local124 import PANELS
    from math import factorial,comb
    last=[]
    for no,rows in enumerate(PANELS):
        cap=0
        for ll,rr,triple in rows:
            l=F(ll,1000);r=F(rr,1000)
            check(all(l>=b or r<=a for a,b in last))
            last.append((l,r))
            check(l*H>1423 and l*l*H>1)
            f=1+sum(triple)
            for n,m in zip((5,2,4,11),(*triple,f)):
                check(F(n,18)-m*r>F(5,H) and (m+1)*l-F(n,18)>F(5,H))
            cap+=r-l-max(F('1.95')*rt(r/H)[1],F('4e-8')*r)
            j,b,d=triple
            z=sum((-1)**(i+k)*comb(b,i)*comb(d,k)*9**(j+i+d+1)*
                  (factorial(f)//(j+i+k+1)) for i in range(b+1) for k in range(d+1))
            w=abs(z)
            for a in range(2,194):
                while w and w%a==0:w//=a
            check(0<w<l*H)
            print(no+1,ll,rr,triple,'alpha',z,'stripped',w)
        check(cap>[F('.21996'),F('.22189')][no])
        print('ln M/n lower [1e-8]',floor(cap*10**8))
    check(F('.177513312253')-F('.0699416461')+F('1.5e-7')+hi(2)/H<F('.107572'))
    check(F('.177513312252')-F('.072156438')-F('1.5e-7')-F('.000047')>F('.10530'))
    check(2*F('.107572')==F('.215144')<F('.3104')*lo(2))
    check(F('.21996')-F('.215144')>F('.0048'))
    check(F('.22189')-F('.215144')>F('.0067'))
    check(F('.49335')-F('.21996')-F('.22189')==F('.05150'))
    check(F('.21996')+F('.22189')-F('.107572')==F('.334278'))
    c=F('.00025')
    check(F('.0004')*F(11,18)+F(3,H)<c and c*c*H>F('.612'))
    check(F('1.0004')*F(11,18)+F(1,H)<F('.612') and F('.94')/rt(c*H)[0]<F('.01'))
    check(2*c*(F('2.01')+hi(F('.612')/c))<F('.005'))
    check(F(15000,1)/F('.27')<56000)
    print('two local lattices and orbit transfer PASS')
if __name__=='__main__':
    moment();period();arithmetic();marks();panels()
    print('F124 PASS')
