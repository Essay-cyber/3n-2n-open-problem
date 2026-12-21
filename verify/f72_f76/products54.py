"""Two-period quadratic certificates, Python 3.10+ integer arithmetic only."""
from math import gcd, isqrt, prod
from period50 import factors, index

def require(c):
    if not c: raise ArithmeticError('failed exact check')
def det(u,v):
    return u[0]*v[1]-u[1]*v[0]
def dot(u,v):
    return sum(x*y for x,y in zip(u,v))
def mul(u,k):
    return tuple(x*k for x in u)
def sub(u,v,k):
    return tuple(x-y*k for x,y in zip(u,v))
def nearest(a,b):
    return (2*a+b)//(2*b)
def gauss(u,v,T):
    x,y=T(u),T(v)
    while True:
        if dot(y,y)<dot(x,x):
            x,y=y,x;u,v=v,u
        if 2*abs(dot(x,y))<=dot(x,x):return u,v
        k=nearest(dot(x,y),dot(x,x))
        v=sub(v,u,k);y=sub(y,x,k)

def equations(J,B,D,s):
    """Return conditions only after checking all of their degree hypotheses."""
    m=B+D+1;N=J+B+D;A=J+D
    require(J<m and m<J+s and 1<=s<=D)
    seen=set()
    for p,q in factors(J,B,D,s):
        high=q>=J+s
        if high:require(q<=N and q>m)
        else:
            require(B+s<q<J and 3*q>N+s and q<m and 2*q<=N and 2*q>=J+s)
        if p==2:
            if not high:
                require((2,2*q) in list(factors(J,B,D,s)))
            yield 2,int(not high),int(high)
        else:
            require(p not in seen)
            seen.add(p)
            if p==3:
                a=q if high else 2*q
                yield 3,int(a>=A),-1 if a==A else int(a<A)
            else:
                v=9 if high else 81
                yield p,((v-1)*pow(9,A,p))%p,(v*pow(-8,m,p))%p
def basis(J,B,D,s):
    u,v=(1,0),(0,1)
    for p,a,b in equations(J,B,D,s):
        if dot(u,(a,b))%p==0: u,v=v,u
        k=dot(v,(a,b))*pow(dot(u,(a,b)),-1,p)%p
        v=sub(v,u,k);u=mul(u,p)
    require(abs(det(u,v))==index(J,B,D,s))
    for p,a,b in equations(J,B,D,s):
        require(dot(u,(a,b))%p==dot(v,(a,b))%p==0)
    return u,v

def coords(u,C):
    a,b=C
    d=det(a,b);x=det(u,b);y=det(a,u)
    require(not x%d and not y%d)
    return x//d,y//d
def product(u,v):
    return u[0]*v[0],u[0]*v[1]+u[1]*v[0],u[1]*v[1]
def rowbasis(rows):
    rows=list(rows)
    for k in range(3):
        while True:
            j=min((j for j in range(k,len(rows)) if rows[j][k]),key=lambda j:abs(rows[j][k]))
            rows[k],rows[j]=rows[j],rows[k]
            a=rows[k]
            if a[k]<0:a=rows[k]=mul(a,-1)
            for i in range(len(rows)):
                if i!=k: rows[i]=sub(rows[i],a,nearest(rows[i][k],a[k]))
            if not any(v[k] for v in rows[k+1:]):break
    require(all(not any(v) for v in rows[3:]))
    return rows[:3]
def determinant(u,v,w):
    return u[0]*det(v[1:],w[1:])-u[1]*det(v[::2],w[::2])+u[2]*det(v,w)
def reduce3(rows):
    # Exact size reduction in dimension three. Used only to find trial rows.
    a,b,c=rows
    while True:
        a,b=gauss(a,b,lambda x:x)
        aa=dot(a,a);ab=dot(a,b);bb=dot(b,b)
        d=aa*bb-ab*ab
        c=sub(c,b,nearest(aa*dot(b,c)-ab*dot(a,c),d))
        c=sub(c,a,nearest(dot(a,c),aa))
        if 4*(aa*dot(c,c)-dot(a,c)**2)>=3*d:return a,b,c
        b,c=c,b
def linear_combination(k,rows):
    return tuple(dot(k,r) for r in zip(*rows))
def square_change(C):
    u,v=C
    return product(u,u),product(u,v),product(v,v)
def inside(v,T):
    a,b,c=T
    d=determinant(a,b,c)
    return not any(r%d for r in [determinant(v,b,c),determinant(a,v,c),determinant(a,b,v)])
def discriminant(row):
    a,b,c=row
    return b*b-4*a*c

def run(M,B,s,filename=None):
    J=2*B;D=M-B;A=J+D;m=M+1;n=3*m;t=(s-1)//2
    require(0<t<B and t<D and s%2==1)
    X,H,L=6**n,4**n,3**n
    S=3**(n-2*A);sg=(-1)**m
    im=index(J+t,B+t,D-t,1)
    i0=index(J,B,D,s)
    ip=index(J-t,B-t,D+t,s+2*t)
    require(im%i0==i0%ip==0)
    h=gcd(im//i0,i0//ip)
    # Coordinates (a,b) for aY+b in the two affine lattices.
    tocoef=lambda u:(sg*u[0],S*u[1])
    toT=lambda u:(u[0]*L,u[0]*X+u[1]*H)
    C=gauss(*(tocoef(v) for v in basis(J-t,B-t,D+t,s+2*t)),toT)
    B0=gauss(*(tocoef(v) for v in basis(J,B,D,s)),toT)
    G=[coords(u,C) for u in B0]
    require(abs(det(*G))==i0//ip)
    BC=rowbasis(product(u,v) for u in G for v in [(1,0),(0,1)])
    content=gcd(*G[0],*G[1])
    require(abs(determinant(*BC))==content*(i0//ip))
    # h*B0*C is contained in B0^2 + Aminus*C without computing Aminus.
    generators=[mul(v,h) for v in BC]
    T=reduce3(generators)
    require(abs(determinant(*T))==abs(determinant(*generators)))
    require(all(inside(v,generators) for v in T))
    W=square_change(C)
    Z=square_change(list(map(toT,C)))
    choices=[]
    for v in T:
        coeff=linear_combination(v,W)
        q=linear_combination(v,Z)
        a,b,c=coeff
        require(q==(a*L**2,2*a*L*X+b*L*H,a*X**2+b*X*H+c*H**2))
        require(discriminant(q)==discriminant(coeff)*(L*H)**2)
        choices.append((sum(map(abs,q)),v,q,coeff))
    choices.sort()
    # Bound the first Euclidean minimum in the central affine lattice.
    l0=toT(B0[0]);l1=toT(B0[1])
    no_linear=dot(l0,l0)>=40*H**2
    require(dot(l0,l0)<=dot(l1,l1) and 2*abs(dot(l0,l1))<=dot(l0,l0))
    huge=i0*S*L>2*H
    nsmall=sum(w[0]<H**2 for w in choices)
    irr=sum(w[0]<H**2 and w[3][0]!=0 and
            (discriminant(w[2])<0 or isqrt(discriminant(w[2]))**2!=discriminant(w[2])) for w in choices)
    a0,g,q,c=choices[0]
    neg=discriminant(q)<0
    # Sym^2(B) in integral coordinates of C
    beyond=not inside(g,square_change(G))
    certdet=abs(determinant(*(w[2] for w in choices)))
    require(certdet==(S*H*L)**3*ip**2*i0*content*h**3)
    if filename:
        import json,sys
        if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
        data={'M':M,'B':B,'s':s,'n':n,'h':h,'C':C,'B_coordinates_in_C':G,
              'coefficient_order':'descending, G(x+L*t) multiplied by 16^n',
              'rows':[{'C_product_coordinates':v,'scaled_interval':qv,'polynomial':cv} for _,v,qv,cv in choices]}
        with open(filename,'w',encoding='utf8') as f:json.dump(data,f,indent=2)
    return (M,B,s,n,h,huge,no_linear,nsmall,irr,neg,beyond,(H**2//a0).bit_length()-1,
            (H**2//choices[-1][0]).bit_length()-1)


if __name__=='__main__':
    print("M B s n h large_area central_norm independent irreducible first_negative outside_central bits_first bits_all")
    for M,B,s in [(628,297,127),(1000,473,201),(2000,946,401)]:
        item=run(M,B,s,'cert'+str(3*(M+1))+'.json')
        print(*item,flush=True)
        require(item[5] and item[6] and item[7:9]==(3,3) and item[10])
        require(item[9] or M==2000)
    print("QUADRATIC CERTIFICATES PASS")
