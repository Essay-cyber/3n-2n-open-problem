from prime119 import *
def abits(K):
    # For every quotient h find all single-carry triples.
    y=(F(1),F('.443'),F('.557'));R=sum(y)
    cuts=sorted({x/i for x in (*y,R) for i in range(1,K+2) if x*(K+1)>=R*i})
    val=0;count=0
    for l,u in zip(cuts,cuts[1:]):
        x=(l+u)/2;j,b,d=(v//x for v in y);h=R//x
        if h!=j+b+d+1:continue
        check(j>=d and 1<=h<=K)
        count+=1
        a=comb(h,b);Z=a
        for i in range(1,b+1):
            a,r=divmod(-9*a*(j+i)*(b-i+1),i*(h-b+i));check(r==0)
            Z+=a
        check(Z!=0);Z=abs(Z)
        for p in range(2,193):
            while Z%p==0:Z//=p
        if Z>1:val+=Z.bit_length()
    return val,count
def main():
    m=560000000;K=1000
    print('old grid and direct layer estimates; scale 1e9')
    p,x,u,v=rates((1000,443,557),m,300000000,190)
    check(p>F('1.77766') and x<F('.14265') and u<F('1.77446') and v>F('.12524'))
    check(M*(1-F('.6205')/3)-1>m)
    bits,count=abits(K);print('single carry',count,bits)
    check(count==1000 and bits==599147 and 2*m>(K+1)**2 and F(2*m,K+1)>1423)
    def psi(a,m):
        return max(F('.94')*rt(a/m)[1],2*a/10**8)
    def upper(k):
        w=F(2,k+1)
        check(w*m>=1423)
        return w+psi(w,m)
    cost=upper(1000)+upper(3200)+bits*U2/m+hi(2*m)/m
    H0=300000000;X=10**20
    # Integer count for m<=X; for larger m sum sqrt and relative contributions
    check(sum(sum(k*i//2000 for i in (1000,443,557))==k-2 for k in range(2,3201))==800)
    check(33000**2<2*m<33500**2 and 1040**3>2*m and 184**4>2*m and 2**31>2*m)
    check(F('.94')**2<F('.01')**2*33000)
    # Add all higher powers. This also counts those already in the small psi sum.
    hp=(F('1.01')*33500+2*1040+2*31*184)/m
    print('higher prime powers',up9(hp))
    A=F(800,m)*hi(2*m)+F(3,H0)*(1+hi(3200))*hi(2*X)
    B=(F(3,H0)+F(8,10**8))*(1+hi(3200))+F('3.76')*rt(F(6400,X))[1]
    print('tails and exclusions, small and large endpoint costs',up9(cost),up9(A),up9(B))
    g=F('.00352')
    margin('U',g-cost-max(A,B)-hp)
    margin('long backward',ell-g-F('.6205')*(2*U2-g/3)-(hi(8)+g)/M)
    margin('D upper',F('.10877')-F('.0958')*U3-2*hi(2*m)/m-g)
    margin('orbit',ell-F('.11230')-F('.6608')*(U3+F('.11230')/3)-(hi(4)+F('.11230'))/m)
    margin('nearest previous',ell-F('.124948')-hi(3)/m)
    check(3**8>3201)
    margin('phase width',16-5-33/F('3.0958'))
    margin('in-phase',F('.0958')/F('3.0958')*H-16-66454193)
    fixed=F('.0958')/F('3.0958')*(3*M+5)-3+6*hi(2*M)/(F('3.0958')*L3)
    margin('empty',F('.6205')*M-fixed-377716977)
    check(F('.6205')-3*F('.0958')/F('3.0958')-F(6,M)/(F('3.0958')*L3)>0)
    # Predecessor with error strictly between 0 and 2 L_n.
    margin('shifted',ell-g-F('.6205')*(2*U2-g/3)-(hi(8)+g)/M)
    margin('real fill',F('.145')-max(F('.144777426'),F('1.776592')-3*L2)-U2/m)
    print('F119 GRID PASS')
if __name__=='__main__':main()
