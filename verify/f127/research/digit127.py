"""F127. Direct integer tests for shifted cuts and classification of one-digit data."""
from model127 import *
def check_one(n):
    N,d,a,b,z=data(n)
    m=9*n//100;t=n//10
    P0,S,T,_,_,x,L,_=inputs(n,[m,t])
    Y=x//1+1;A=(Y<<n)-3**n
    check(0<A<2**n)
    ans=[]
    for j in (m,t):
        Q=8**(d-j);W=S[j][0]
        r=b*x-a*P0-T[j]
        check(0<r<r+b*L<F(1,2))
        e0=(Q*r)//1+1;e1=below(Q*(r+b*L))
        check(0<e0<=e1)
        U=T[j]//1+1;E=Q*U-a*W
        if j==m:
            check(e1*(e1+1)<Q)
            got=(U+a*P0)%b==0 and Q//e1<=Q//E<=Q//e0
            check(got==(Y-x<L))
            ans.append(int(got))
        # Inject a genuine small-error example for the modified numerator,
        # keeping P0 and low terms fixed.
        M=8**j
        Ap=ceil(x/2)+(A-ceil(x/2))%M
        check(x/2<=Ap<=3*x/4)
        k=(A-Ap)//M
        up=b*Y-a*P0;wp=W+b*k;ep=Q*up-a*wp
        check(wp>0 and e0<=ep<=e1 and F(ep,Q)==r+F(b*Ap,1<<n))
        pred=next_digit(F(a*wp,Q),up,1)
        check(pred+1==Q//ep)
        if j==m:
            check(Q//e1<=pred+1<=Q//e0 and Q//(pred+1)==ep)
            check((8**j*ep//a - (r*Q*8**j//a))//b==Ap)
        else:
            lo=max(e0,Q//(pred+2)+1);hi=min(e1,Q//(pred+1))
            check(lo<=ep<=hi)
            ans.append((hi-lo+1).bit_length())
    return ans
def run():
    lo=200;hi=2000
    rows=[check_one(n) for n in range(lo,hi+1)]
    print("original n range",lo,hi,"count",len(rows),"hits",sum(x for x,y in rows))
    print('modified direct CF checks',2*len(rows),'reconstructions',len(rows))
    print('m=floor(n/10) width bits, n=200,500,1000,1500,2000',
          *(rows[k-lo][1] for k in (200,500,1000,1500,2000)))
    print('F127 digit tests PASS')
if __name__=='__main__':run()
