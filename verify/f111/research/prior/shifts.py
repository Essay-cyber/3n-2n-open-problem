from triple import build,poles,lcm,F,height,v,check
import json
def shifts():
    for b,M in [(35,74),(44,93),(70,148)]:
        n=3*(M+1);a=2*b-1;d=M-b
        fp=open("mom"+str(n)+".jsonl","w",encoding="utf-8")
        for k in [0,1,-1,2,-2,3,-3,4,-4,5,-5,6,-6,7,-7,8,-8,9,-9,10,-10]:
            z=build(poles,(1,1,1,-2),a,b+k,d-k)
            E=lcm(*(x.denominator for x in z))
            print(json.dumps([k,E,[int(E*x) for x in z]]),file=fp,flush=True)
            h=height(z,n)
            print(n,k,*[v(E,p) for p in [2,3,5,7,17]],h[6],h[-1],flush=True)
        fp.close()
if __name__=="__main__":shifts()
