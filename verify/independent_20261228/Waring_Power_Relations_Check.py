"""Exact finite certificates for Waring_Power_Relations_20261227.md.
Python 3.9+. No third-party packages and no scan of Waring indices.
"""
from fractions import Fraction as F
from math import gcd, lcm, factorial

def check(ok,detail):
 if not ok:
  raise ArithmeticError(detail)

def mul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,r in enumerate(a):
  for j,s in enumerate(b):
   c[i+j]+=r*s
 return c

def forms(b):
 B=b+1
 D=b*B
 U=[b*b,b-1,1]
 V=[D,b,1]
 L=[2*b*B*B,2*D,2*b+1]
 K=[1+2*b**3,2*(b*b-b-1),2*b+1]
 g=mul(mul(U,U),L)
 return [[0,1],[-1,1],U,V,L,K]+[[-D]+[t*c for c in U] for t in (9,81,729,6561)]+[[D*D+t*g[0]]+[t*c for c in g[1:]] for t in (9,81,729,6561)]

def det(M):
 # Fraction-free elimination, maintaining the fixed size at specialization.
 sign=1
 d=1
 for j in range(len(M)-1):
  if not M[j][j]:
   idx=next((i for i in range(j+1,len(M)) if M[i][j]),None)
   if idx is None:return 0
   M[j],M[idx]=M[idx],M[j]
   sign=-sign
  for i in range(j+1,len(M)):
   for k in range(j+1,len(M)):
    M[i][k],rem=divmod(M[i][k]*M[j][j]-M[i][j]*M[j][k],d)
    check(rem==0,"Bareiss division")
  d=M[j][j]
 return sign*M[-1][-1]

def res(a,b):
 n,m=len(a)-1,len(b)-1
 return det([[0]*j+a+[0]*(m-1-j) for j in range(m)]+[[0]*i+b+[0]*(n-1-i) for i in range(n)])

def value(f,x):
 w=0
 for a in reversed(f):w=w*x+a
 return w

def interp(vals):
 # Forward differences in the falling-factorial basis.
 out=[0]*len(vals)
 term=[1]
 for i in range(len(vals)):
  check(vals[0]%factorial(i)==0,"integer interpolation")
  c=vals[0]//factorial(i)
  for j,s in enumerate(term):out[j]+=s*c
  term=mul(term,[-i,1])
  vals=[b-a for a,b in zip(vals,vals[1:])]
 while out and out[-1]==0:out.pop()
 return out

def strip(f,x):
 while f and not value(f,x):
  g=[f[-1]]
  for a in f[-2:0:-1]:g.insert(0,a+g[0]*x)
  f=g
 return f

def primitive(f):
 den=lcm(*(x.denominator for x in f))
 f=[int(den*x) for x in f]
 d=gcd(*f)
 return [int(x//d) for x in f]

def data(i,j):
 v=[]
 for b in range(85):
  arr=forms(b);a=arr[i];c=arr[j] if j!=i else [k*x for k,x in enumerate(a) if k]
  v.append(res(a,c))
 f=interp(v)
 for b in [-5,91]:
  arr=forms(b);a=arr[i];c=arr[j] if j!=i else [k*x for k,x in enumerate(a) if k]
  check(value(f,b)==res(a,c),"independent specialization")
 check(bool(f),("identically zero",i,j))
 for t in [0,-1,F(-4,3),F(-1,2),F(-1,3),F(-2,3),F(1,3)]:f=strip(f,t)
 return primitive(f)

cert={
 5: [(6,6),(8,8)],
 7: [(0,5),(0,10),(0,12),(0,13),(1,4),(1,10),(1,11),(1,13),(2,4),
     (3,5),(4,6),(4,8),(4,9),(5,6),(5,8),(5,9),(6,12),(7,7),
     (8,10),(8,11),(8,13),(9,9),(9,12),(10,10),(11,11),(13,13)],
 13:[(0,11),(5,7),(6,10),(6,13),(7,11),(7,12),(9,10),(9,13)],
 19:[(1,12),(4,7),(8,12),(12,12)],
 31:[(7,10)],
 43:[(9,11)]
}

def certificates():
 witnesses={pair:p for p,rows in cert.items() for pair in rows}
 check(len(witnesses)==sum(map(len,cert.values()))==42,"table size")
 for p in cert:
  check(all(p%i for i in range(2,p)),"witness must be prime")
 counts=[0,0]
 for i in range(14):
  for j in range(i,14):
   f=data(i,j)
   if len(f)==1:
    check(f[0]!=0 and (i,j) not in witnesses,"wrong constant entry")
    counts[0]+=1
   else:
    p=witnesses[i,j]
    check(f[-1]%p and all(value(f,x)%p for x in range(p)),(i,j,p))
    counts[1]+=1
 check(counts==[63,42],counts)
 print("105 resultants passed: 63 constants and 42 modular certificates.")

def degree_check():
 ds=[1,1,2,2,2,2]+[3]*4+[6]*4
 check(sum(ds)==46,"total degree")
 maxnorm=0
 for i,d in enumerate(ds):
  eps=int(i in (4,5) or i>=10)
  for j in range(d+1):
   poly=interp([forms(b)[i][d-j] for b in range(8)])
   check(len(poly)-1<=j+eps,("degree",i,j))
   for b in [-1,23]:
    check(value(poly,b)==forms(b)[i][d-j],"coefficient interpolation")
   maxnorm=max(maxnorm,sum(map(abs,poly)))
 check(maxnorm<10**6,"norm")
 print("All coefficient degree bounds passed. Maximal norm:",maxnorm)

def log_bounds(x):
 # Enclose log(x) for 1 <= x <= 10 by a positive atanh expansion.
 z=(F(x)-1)/(F(x)+1)
 n=100
 lo=sum(2*z**(2*j+1)/(2*j+1) for j in range(n))
 return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))

def bounds():
 lo3,hi3=log_bounds(3)
 lo10,hi10=log_bounds(10)
 check(9*lo10>20 and 10**9>3000**2*5*9*hi10,"u and log m")
 check(F("1.001")**2*4<5*20 and F("1.001")*F("1.5")<F("1.502"),"s,d")
 check(F("1.502")*(F(5,3000*20)+F("3.003")+F("2.2")/20)/5 < F(".94"),"A cost")
 check(F(".99")*lo3>F("1.07") and 2*hi3<F("2.2") and 64<2**7,"A constants")
 check(6*log_bounds(2)[1]<5,"log 64")
 # 2r+2 <= 2 sqrt(m) + 2 < m / 100 for m>=10^9.
 check(2*F(1,30000)+F(2,10**9)<F(".01"),"A scale")
 x=3200000000
 logx0,logx1=log_bounds(F(16,5))
 check(5407**2*5*(logx1+9*hi10)<x<5408**2*5*(logx0+9*lo10),"example")
 check(19683==3**9 and 9+F(".0023")*10**9<F(".00231")*10**9,"E size")
 check(F(".3345")-F(".3327")==F(".0018"),"q0")
 check(F(".3327")-F(".00231")==F(".33039"),"y")
 check(F(".00231")+F(".0018")+F(13,10**9)<F(".0042") and 3**13>10**6,"K")
 check((F(".0042")+F(".3345"))*hi3+F(1,10**9)<log_bounds(2)[0],"log2")
 check(11*hi10 < 24*lo3,"prime cutoff")
 check(69*(F(".0042")+F(26*24+4,10**9))<F(".290")<F(".33039")-F(2,10**9),"B cost")
 print("Both effective parameter ranges passed.")

def ratio_check():
 rows=[{2:1,3:-1},{1:1,3:1,2:-1}]
 rows+=[{5+h:1,2:-1} for h in range(1,5)]
 rows+=[{3:2,5:1,2:-2,4:-1}]
 rows+=[{9+h:1,2:-2,4:-1} for h in range(1,5)]
 columns=[2,1,6,7,8,9,5,10,11,12,13]
 check(abs(det([[row.get(i,0) for i in columns] for row in rows]))==1,"unimodular minor")
 for b in (F(1,5),F(-5,9),F(-1,7)):
  for z in (F(13,27),F(-7,81),F(11,17)):
   raw=forms(b)
   vals=[value(g,z) for g in raw]
   r=[v/(g[-1]*z**(len(g)-1)) for g,v in zip(raw,vals)]
   D=b*(b+1)
   t=-z*vals[2]/D
   u=vals[2]**2*vals[4]/D**2
   want=[vals[2]/vals[3]]+[(a+F(1,9**i))/a for a in [t,u] for i in range(5)]
   for row,v in zip(rows,want):
    got=F(1)
    for j,k in row.items():got*=r[j]**k
    check(v==got,"normalized ratio")
 print("11 normalized ratios and the determinant-one minor passed.")

def series_check():
 # Illustrations of the tail bound, including the case l=3.
 total=0
 for prime in (2,3,5,7,11,13):
  for e in range(1,prime):
   for g in ([1,2,2],[1,-1,0,2],[1,0,0,0,1]):
    a=F(e,prime)
    f=[F(1)]
    d=len(g)
    for j in range(1,3*d+1):
     c=sum((a*i-j+i)*g[i]*f[j-i] for i in range(1,min(j,len(g)-1)+1))/j
     check((c*prime**(2*j)).denominator==1,"coefficient denominator")
     f.append(c)
    for D in range(1,d//2+1):
     check(any(f[D+1:D+d+1]),"differential tail gap")
    total+=1
 print(total,"sample formal series passed.")

if __name__=="__main__":
 bounds()
 degree_check()
 certificates()
 ratio_check()
 series_check()
