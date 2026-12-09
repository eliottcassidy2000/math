"""Compile/run from this directory. Python verifies the compressed receipts."""
from collections import Counter
from math import gcd
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from os import environ

with TemporaryDirectory() as tmp:
    exe = str(Path(tmp) / "completion")
    run(["g++","-std=c++20","-O3","-march=native","-fopenmp","completion.cpp","-o",exe],check=True)
    def read(mode,n):
        lines=check_output([exe,mode,str(n)],env={**environ,"OMP_NUM_THREADS":"4"},text=True).splitlines()
        return Counter(dict(tuple(map(int,line.split())) for line in lines))
    a = {n:read("full",n) for n in range(5,10)}
    b = {n:read("fixed",n) for n in (9,10)}
    for n,hist in a.items():
        assert sum(hist.values()) == 2**(n*(n-3)//2)
        assert all(c%(n//gcd(n,h))==0 for h,c in hist.items())
    assert sum(b[9].values())==32768 and sum(b[10].values())==524288
    assert all((a[9][h]-b[9][h])%2==0 for h in a[9].keys()|b[9].keys())
    assert all(c%2==0 for c in b[10].values())
    assert len(a[9])==1482 and (min(a[9]),max(a[9]))==(75,3357)
    assert sum(c%2 for c in b[9].values())==590
    assert len(b[10])==3039 and sum(c%4==2 for c in b[10].values())==1544
    assert (min(b[10]),max(b[10]))==(125,15745)
    S=set.union(*(set(x) for x in a.values()))
    assert all(h in S for h in range(23,2883,2)) and 2883 not in S
    assert 2969 not in S and b[10][2969]==30
    assert 3269 not in S and b[10][3269]==78
    assert a[8][63]==16 and 63 not in a[5] and 63 not in a[6] and 63 not in a[7]
    print("Strong prefix 23..2881 at n<=9, first miss 2883 at n<=9; selected folded order-ten coefficients:",{h:b[10][h] for h in [2969,3269]})
