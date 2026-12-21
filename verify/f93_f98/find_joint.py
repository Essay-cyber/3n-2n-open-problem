from localtop import *
from random import Random
def top(p,b,d):
    s=calc(p,b,d)
    return any(s)
def search(N=900000):
 r=Random(133)
 counts=[0]*5
 for j in range(N):
    b=r.randrange(2,7)
    for _ in range(8):b=13*b+r.randrange(7)
    lo=(5268*b+4732-1)//4732; hi=5271*b//4729
    # choose a possible d within each block of 7^7
    W=7**7
    t=r.randint(lo//W,hi//W)
    if not leading(7,b//W,t):continue
    counts[0]+=1
    d=t*W+sum(r.randrange(7-b//7**i%7)*7**i for i in range(7))
    if not lo<=d<=hi:continue
    counts[1]+=1
    x=calc(7,b,d)
    if not all(x):continue
    counts[2]+=1
    y=calc(11,b,d)
    if not all(y):continue
    counts[3]+=1
    z=calc(13,b,d)
    if not all(z):continue
    print(b,d,b+d,3*(b+d+1),x,y,z,flush=True)
    counts[4]+=1
    if counts[4]>=4:break
 print('counts',counts)
search()
