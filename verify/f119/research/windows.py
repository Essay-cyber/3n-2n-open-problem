"""Use --scan to recompute all 32 blocks, --jobs 1 by default. Python 3.10+, Linux 64-bit/GMP."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from subprocess import check_output, run
from argparse import ArgumentParser
def check(b):
    if not b:raise ArithmeticError('window mismatch')
def exact(i):
    r=pow(3,i,2**i)
    return (r>>(i-52)) & (2**52-1)
def main():
    ap=ArgumentParser();ap.add_argument('--scan',action='store_true');ap.add_argument('--jobs',type=int,default=1)
    args=ap.parse_args();path=Path(__file__).resolve().parent
    check(3**200<2**317 and 3**16<2048*2**15 and 3**100*2**52<2048*4**100)
    for i in range(2,100):
        check((3**i-1)//(2**i-1)==3**i//2**i)
    rows=(path/'window119.log').read_text().strip().splitlines();check(len(rows)==32)
    closest=2**52
    for k,row in enumerate(rows):
        cols=row.split();check(cols[-1]=='PASS')
        a,b,g,l,num,hits,dist,pos=map(int,cols[:-1])
        check(a==100+k*2**26 and b==a+2**26-1 and a<=pos<=b)
        check(g==52+sum(1+(117*(16<<j)+199)//200 for j in range(22)))
        check((l,num,hits)==(2**22,2**26,0) and dist>4096)
        closest=min(closest,dist)
    print('integer checks 2..99 PASS; 32 contiguous logs; min',closest)
    with TemporaryDirectory() as t:
        exe=str(Path(t)/'window119')
        run(['gcc','-std=c11','-Wall','-Wextra','-O3',str(path/'window119.c'),'-lgmp','-o',exe],check=True)
        def block(a,dep):return check_output([exe,str(a),str(dep)],text=True).strip()
        for a in (100,567,8128,20331):
            parts=block(a,9).split()
            check(parts[-1]=='PASS' and parts[4]=='8192')
        print('32768 direct checks of leaf residues PASS')
        if args.scan:
            with ThreadPoolExecutor(max_workers=args.jobs) as ex:
                out=list(ex.map(lambda k:block(100+k*2**26,22),range(32)))
                check(out==rows)
            print('full scan matches 32 logs')
    print('F119 WINDOWS PASS')
if __name__=='__main__':main()
