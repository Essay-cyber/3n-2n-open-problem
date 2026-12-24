"""F125. Rational certificates for the analytic estimates. Python 3.10+."""
from math120 import F,lo,hi,rt,H,check,floor
def out(label,l,r):
    print(label, floor(l*10**12),-floor(-r*10**12),'in units of 1e-12')
def ent(x,y):
    return (x*lo(x)-y*hi(y)-(x-y)*hi(x-y),
            x*hi(x)-y*lo(y)-(x-y)*lo(x-y))
def base():
    a,b=ent(F(1,2),F(1,3))
    eps=(20+4*hi(H))/H
    check(eps<F('5e-8'))
    check(a-eps>F('.3182570') and b+eps<F('.3182572'))
    out('M entropy',a,b)
    k=F(31,125);z=F(1,3)-k
    l,u=ent(F(1,2),z)
    L=k*lo(8)-u;U=k*hi(8)-l
    out('tail rate',L,U)
    check(L-eps>F('.28723') and U+eps<F('.287231'))
    check(F(1,3)-k-F(2,H)>F('.08') and F(1,6)-F(2,H)>F('.16'))
    check((F(1,3)+F(1,H))/(8*(F(1,6)-F(1,H)))<F(1,3))
    check(hi(8)<3 and hi(10)<3)
    w=F(8287,20000)
    a,b=w*lo(2)-hi(2)/H,w*hi(2)
    check(a>F('.2872054') and b<F('.2872056'))
    out('dyadic weight',a,b)
    check(lo(F(4,3))>F('.28768') and F('.28723')-b>hi(4)/H)
    check(hi(H)/H<F('1.01e-8'))
    low=F('.3182570');high=F('.3182572')
    check(low-b>F('.0310514') and high-a<F('.0310519'))
    check(F('.3182572')<11*F('.0310514'))
    check(low*H>33*hi(H))
    check(F('.03176')-F('.0310519')-hi(2)/H>F('.00070'))
    check(F('.03176')-F('.0310519')-hi(3)/H>F('.00070'))
    check((11*F('.0310514')-high-11*hi(4)/H)/20>F('.001165'))
    check(11*(F('.0310519')+hi(2)/H+hi(H)/H)-low<20*F('.001166'))
    check(low-hi(H)*10/H>10*F('.03176'))
    print('entropy, truncation, dimension thresholds PASS')
def windows():
    for i in range(5):
        a=F(3370+318*i,10000);b=a+F(318,10000)
        check(a>F(1,3)+F(3,H) and b<F(1,2)-F(3,H))
        check(F(11,18)-F(3,H)>b and 2*a>F(11,18))
        check(a*H>1423 and a*a*H>1)
        err=max(F('1.95')*rt(b/H)[1],F('4e-8')*b)
        check(b-a-err>F('.03176'))
        print('shared band',i+1,a,b,'lower x1e12',floor((b-a-err)*10**12))
    cap=F('.159')+max(F('3.90')*rt(F('.496')/H)[1],F('4e-8')*F('.496'))
    check(cap<F('.15906'))
    check((F('.3182570')-cap)/5-hi(H)/H>F('.03176'))
    print('window coefficients PASS')
def old():
    e,E=F('.633232590722'),F('.633232590723')
    b,B=F('.177513312252'),F('.177513312253')
    g,G=F('.0699416461'),F('.072156438')
    small=F('.000047');eps=F('.00000015')
    check((100+10*hi(H))/H<eps)
    D=e-2*G-eps;D1=E-2*g+eps
    check(D-small>F('.488872') and D1<F('.49335'))
    check(F('.21996')+F('.22189')-F('.215144')==F('.226706'))
    check(D-small-F('.215144')>F('.273728'))
    check(hi(2)/H<F('.000000001'))
    s0=6*(b-eps-small)-E-eps-4*G
    s1=6*(B+eps+hi(2)/H)-e+eps+small-4*g
    out('old Euclidean threshold x4',s0,s1+3*hi(H)/H)
    check(s0-3*hi(2)/H>4*F('.035734') and s1+3*hi(H)/H<4*F('.038033'))
    check(s0-3*hi(2)/H>5*F('.028587') and s1+3*hi(H)/H<5*F('.030426'))
    l=lo(F(4,3));h=hi(F(4,3))
    a=2*D-3*h-6*small-3*hi(2)/H
    z=2*D1-3*l+small+3*hi(H)/H
    out('normalized threshold x4',a,z)
    check(a-3*hi(2)/H>4*F('.0286') and z<4*F('.031'))
    check(D1-l<F('.205668') and 3*(D-l-hi(2)/H-2*small)>D1)
    check(hi(H)/H<F('.000000011'))
    print('old splitting bounds PASS')

def thin():
    # k even, 10 <= k <= n/(100 ln n). Keep all five bands.
    b0,b1=F('.2872054'),F('.2872056')
    low,high=5*F('.03176'),F('.15906')
    check(low>F('.15879') and high<b0)
    check(b1+F('.12')/10<F('.3182570'))
    r=2*min(low,b0-high)
    check(r>F('.25629'))
    check(r-F('.12')-(2+hi(3)/lo(H))/100>F('.115'))
    check(H>100*990000*hi(H))
    print('thin margin x1e12 lower',floor((r-F('.12')-(2+hi(3)/lo(H))/100)*10**12))
    print('variable even group count PASS')
    # Prediction with k>=1000. The spare half also has weight <.15906 n.
    check(b1+F('.12')/1000+hi(2*H)/H-low<high)
    hmin=b0+(F('.12')-2*high)/1000-hi(H)/H
    check(hmin>F('.287007'))
    check(F('.28723')+lo(3)/2000-hi(F(3,2))/H>hi(F(4,3)))
    check(lo(F(4,3))-F('.287231')>hi(2)/H)
    rate=2*F('.287231')-lo(F(4,3))-hmin+hi(16)/H
    check(rate<-F('.000224'))
    print('normalized prediction log width /n upper x1e12',-floor(-rate*10**12))
    print('partial quotient prediction PASS')
if __name__=='__main__':
    base();windows();old();thin()
    print('F125 certificate PASS')
