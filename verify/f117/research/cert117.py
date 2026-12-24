"""F117 rational certificate. Python 3.10+.  No floating-point decisions."""
from analytic44 import F,log,rt,M0,check
def q(x):return F(str(x))
def show(label,x,goal,lower=True):
    x=F(x);goal=q(goal)
    check(x>goal if lower else x<goal)
    y=x*10**9 if lower else -x*10**9
    k=y.numerator//y.denominator
    print(label, 'lower' if lower else 'upper', k if lower else -k)
def lo(key,x,c):show(key,x,c)
def hi(key,x,c):show(key,x,c,False)
l,L=log(2);t,U=log(3);E,Fh=3*log(F(4,3))[0],3*log(F(4,3))[1]
M=44739275
check(M==M0 and M//20+2==2236965 and M//40+1==1118482)
p=q('1.77642774');u=q('1.776592');w=q('.144777426');r=q('.145')
f=log(2*M)[1]/M
hi('log-2M',f,'.00000042')
# Lose at most one 3 per prime-power layer of the chosen G.
C=q('.114')*t-9*U/M-f
lo('column3',C,'.125241')
lo('3-check',q('.0182')*t,'.019994')
check((q('.0182')+F(1,M))*U<C)
hi('det-exponent',u-C+r+2*L/M-p,'.019925')
lo('primitive-u',p-w-L/M,'1.63165')
hi('scalar-lift',(3+F(5,M))*L+r-q('1.63165'),'.59280')
er=max(q('1.95')*rt(F(8,5*M))[1],q('0.00000004')*F(8,5))
lo('tag-product',q('.6')-er,'.5996')
lo('narrow-tag',q('.574')-er,'.5736')
lo('tag-and-3',q('.5736')+q('.019994'),'.59280')
hi('interval-width',(3+F(6,M))*L+r-q('1.63165')-q('.125241'),'.46756')
hi('2-check-cost',5*L/M+2*f,'.000001')
hi('whole-Z',max(w,u-E)+L/M,'.914')
lo('low-P-2Z',q('1.49201394')-2*q('.330015')-L/M,'.83198')
lo('high-P-2Z',p-2*(q('1.776589997')-q('1.1608'))-L/M,'.54484')
# Common denominators of rows 0..m+1.
B=q('.05')*(1+log(21)[1])
psi=q('.05')+max(q('.94')*rt(F(1,20*M))[1],q('0.00000002')/20)
hi('binomial',B,'.202227')
hi('theta',psi,'.050032')
hi('lost-primes',B+psi,'.2523')
higher=2*rt(F(2,M))[1]*log(2*M)[1]
hi('higher-powers',higher,'.00775')
hi('row-cost',B+2*psi+higher,'.3101')
hi('2-row-cost',2*f,'.00000084')
b=q('.3975');s=q('.025');rho=q('.18');kappa=q('.0144')
v=Fh-b*l
c=q('.105932');d=q('.000091');eta=q('.04450')
eps=F(10,M)
tmin=q('1.1608')/Fh;tmax=q('1.632')/E
lo('gap',b*l-rho*(Fh+v)-kappa-2*f-eps,'.000022')
lo('late-slope',b*t-s*L-2*rho*v-eps,'.20786')
hi('N-log',(s+b)*L+rho*(Fh+v)+kappa+2*f+eps,'.568359')
hi('common-min',rho*v+eps,'.105754')
z=q('.568359')+c
lo('enough-high-order',q('1.16198')-z*q('1.08')-q('.2523')-4*d-q('.099621'),'.0814')
lo('enough-all',q('1.16198')*(1-z/E)-q('.2523')-4*d,'.0014')
lo('cover-common-large',c+22*(eta-q('.00000042')),'1.06217')
lo('cover-common-any',q('1.08')*(c+22*(eta-q('.00000042')))-q('.099621'),'1.06217')
lo('exhausted',q('1.16198')-q('.099621')-2*d,'1.06217')
lo('full',50*(eta-q('.00000042'))-2*U,'.027')
lo('last-step',E-(b+s)*log(6)[1]-L/M-c-q('.00000042')-d,'.00000439')
lo('first-51',E-b*log(6)[1]-(L+51*log(6)[1])/M-c-q('.00000042')-d-eta,'.00029634')
lo('nonzero',E-q('.2523')-rho*Fh-kappa-2*f-eps,'.4409')
for tag,D,Z,A,h,T in [('low','1.492','.330015','1.193063','1.1608',F(1)),('high','1.90165','.914','1.776592','1.632',tmin)]:
    w1=q(D)-q(Z)-rho*q(h)
    w2=q(D)-q(A)+((1+rho)*b*l-rho*Fh)*T
    lo('late-'+tag,min(w1,w2)-F(6,M),'.353')
hi('combined-cost',q('.3101')+kappa*tmax,'.3374')
lo('exceptional',q('1.90165')-2*(q('.65')+rho*q('1.632'))-3*L/M,'.0141')
print('F117 BOUNDS PASS')
