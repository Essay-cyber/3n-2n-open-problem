"""F126. Directed rational bounds, with logarithms from math120. Python 3.10+."""
from math120 import F,lo,hi,rt,check,H,floor
def q(x):return F(str(x))
def out(s,x,v=10**12):
    print(s,'in 1e-12 units:',floor(x*v),-floor(-x*v))
def run():
    t=F(1,H); l2=lo(2); u2=hi(2);ln=hi(H)/H
    w=F(1,100000); z=2*(ln/l2+2*t)
    # N/n, d/n within t of 1/2, 1/3 respectively.
    ml=F(1,6)-t-w-z;mu=F(1,6)+t
    check(ml>q('.1666565') and mu<q('.1666667'))
    check(q('.0853')<F(1,3)-q('.248') and F(1,3)-q('.248')+2*t<ml)
    check((w-t)/z>320 and 3*z<q('.000001'))
    per=6*(w*u2+ln)*(1+u2/lo(H))
    check(per<q('.00005'))
    out('six witnesses log cost /n upper',per)
    err=max(q('1.95')*rt((F(1,2)+t)/H)[1],q('4e-8')*(F(1,2)+t))
    check(ml-err>q('.16662') and mu+err<q('.16671'))
    check(F(1,3)-q('.248')-err>q('.08530'))
    check(F(1,3)-q('.248')+2*t+err<q('.08537'))
    out('common prime log /n lower',ml-err)
    check(q('.16662')/6-ln>q('.02776'))
    check((q('.16671')+per)/6+hi(2*H)/H<q('.02780'))
    # f0 = ln 3 / 2 - ln 2 / 3. Changes along m in this range.
    f0=lo(3)/2-u2/3;f1=hi(3)/2-l2/3
    check(hi((F(1,2)+t-ml)/ml)<q('.7'))
    check(hi((F(1,2)+t)/(F(1,2)-mu))<1)
    er=3*t+3*ln
    c0=f0-q('.7')*(w+z+t)-t-er
    c1=f1+q('.7')*t+t+er
    check(c0>q('.318249') and c1<q('.318258'))
    b0=(F(1,6)-2*t)*lo(8);b1=(F(1,6)+2*t+w+z)*hi(8)
    check(b0>q('.3465735') and b1<q('.346595'))
    check(ml/(8*(F(1,2)+2*t-ml))>F(1,20))
    check(mu/(8*(F(1,2)-mu))<F(1,12))
    r0=b0-c1;r1=b1-c0+hi(20)*t
    check(r0>q('.02831') and r1<q('.02835'))
    out('R rate lower',r0);out('R rate upper',r1)
    check((ln/l2+2*t)*u2<q('.000001'))
    # v2(E), interval for inverse error and determinant.
    check(lo(F(4,3))>q('.28768') and r1+hi(2)*t<q('.28768'))
    check(q('.02831')-q('.0282')>hi(10)*t)
    check(hi(16)*t+2*q('.02835')-q('.28768')<-q('.23097'))
    check(q('.02835')+u2*t<q('.02836'))
    j=q('.346595')+q('.02836')-q('.28768')+hi(4)*t
    check(j<q('.08728'))
    out('J/s log /n upper',j)
    check(q('.3465735')-q('.000001')>q('.02836'))
    check(q('.16662')-q('.0792')-q('.08728')>per)
    check(2*q('.02776')>q('.02836') and 4*q('.02776')>q('.08728'))
    check(q('.02831')+q('.318249')>q('.34655'))
    # Supply of fresh primes in (N,2n] and size of U.
    check(q('.3182572')+hi(8)*t<q('.31826'))
    check(q('.31826')+q('.05656')+u2*t<q('.37483'))
    check(F(3,2)-t-max(q('1.95')*rt(2*t)[1],q('8e-8'))>q('1.49'))
    check(q('.31826')+q('.37483')+per<q('1.49'))
    check(q('.16662')/6-2*ln>q('.02776') and q('.16671')/6+2*ln<q('.02780'))
    check(2*((q('.16662')-q('.0815'))/6-ln)>q('.02836'))
    check(4*((q('.16662')-q('.03569'))/6-ln)>q('.08728'))
    # F125 cross check for k>=4096, even.
    check(q('.2872054')-q('.51624')/4096-2*ln-q('.0002')>q('.286782')+hi(16)*t)
    check(q('.28723')+lo(3)/2000-hi(F(3,2))*t>hi(F(4,3)))
    print('F126 rational checks PASS')
if __name__=='__main__':run()
