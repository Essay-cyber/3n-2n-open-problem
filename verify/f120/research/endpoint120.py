"""Denominators, tag radius, and end points. Lower margins in units of 1e-9."""
from math120 import *
m=M-1;rho=F('.1999')
for i in range(5,100):
    r=pow(3,i,1<<i)
    check(min(r,(1<<i)-r)*10000**i>11614**i)
check(5807**100*2**52<2048*10000**100)
margin('gap two blocks',ell-F('.78557')*U3-F('.0000002')*(6+F('.78557')+F(10,M))-hi(8)/M)
margin('gap s plus one',F('.78557')-rho*(3+F(5,M))-F(3,M))
margin('single future n units',F('.6645')-(3+F(5,M))*F('.22149'))
margin('complete blocks n units',F('.78557')-(3+F(5,M))*F('.26185'))
margin('loss factor',F(5,10**8)-hi(8)/H)
margin('ratio limit',F('.23822')-(1+rho)*F(15479,15000)+1)
margin('end',F('.166598')-rho/(1+rho))
# Integral saddle log estimates for the scalar test, t=n-1, W=M_t=m or larger.
b=F('.443');d=1-b;v=10+9*b+d;w=8+7*b-d
a,A=rt(v*v-72);g,G=rt(w*w+64*b)
l,u=18/(v+A),18/(v+a);r,t=(w+g)/32,(w+G)/32
check(F('.68')<l<u<F('.69') and F('.69')<r<t<F('.70'))
P=hi(u)+b*hi(1-l)+d*hi(9-l)
p=lo(l)+b*lo(1-u)+d*lo(9-u)
Q=hi(1+8*t)+b*hi(t)+d*hi(1-r)
q=lo(1+8*r)+b*lo(r)+d*lo(1-t)
for i in (F(1,20),F(19,20)):
    sign=1 if i<F(1,2) else -1
    for J in (1-F(1,m),F(1)):
        for B in (b-F(1,m),b):
            for D in (d-F(1,m),d):
                check(sign*(J/i-B/(1-i)-D/(9-i))>0)
                check(sign*(8*J/(1+8*i)+B/i-D/(1-i))>0)
lower=p-Q+3*lo(F(3,2));upper=P-q+3*hi(F(3,2))
print('chi e-9',down(lower),up9(upper))
margin('negligible term',3*L2-P+q-F(1)-(50+2*hi(m))/m)
margin('room',lower-(100+2*hi(m))/m-F('.44762'))
margin('precision',F('.44764')-upper-(100+2*hi(m))/m)
err=max(F('1.95')*rt(F('1.44775')/m)[1],F('.00000004')*F('1.44775'))
margin('scalar CRT',F('.44775')-err-F('.44764')-F('.0000002')*(3+F(6,m)))
margin('unit perturbation',3*lo(F(3,2))-F('.44762')-U2/m)
print('F120 ENDPOINT PASS')
