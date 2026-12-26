"""Check log continuity and certificate inequalities; optional selected small exact powers.
This does NOT authenticate large stored slice values. Rerun block_verify.c to do so.
"""
import csv, sys
rows=list(csv.DictReader(open(sys.argv[1],encoding='utf-8')))
end=int(sys.argv[2]) if len(sys.argv)>2 else 4095
assert rows
assert 3**1000 < 2**1585
for row in rows:
    n,e,h=(int(row[key]) for key in ['N','E','H'])
    w=int(row['upper64_hex'],16)
    assert n==end+1 and n<=e<=n+n//4
    assert h==(1585*e-1000*n+999)//1000 and h<n-64
    assert 0<=w<2**64-1
    if n<=50000:
        assert w==((3**e)>>(n-64)) & ((1<<64)-1)
    end=e
print(f'{len(rows)} blocks; last E={end:,}; arithmetic and continuity PASS.')
if all(int(row['upper64_hex'],16)>0 for row in rows) and int(rows[0]['N'])<=8003:
    assert 151**100 < 2*150**100
    assert all(875*int(row['N'])>6_400_000 for row in rows if int(row['N'])>=8003)
    assert 8003 in [int(row['N']) for row in rows]
    print(f'Finite two-sided bound .755^n holds for 8003 <= n <= {end:,}, if the stored slices are authentic.')
