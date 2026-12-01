"""Supplement the atlas with prime factorizations and greedy Fibonacci digits."""
import csv
from pathlib import Path
import sys
import sympy as S

p=Path(sys.argv[1] if len(sys.argv)>1 else '.')
with (p/'integer-atlas.tsv').open() as a:
    numbers=[int(row['integer']) for row in csv.DictReader(a,delimiter='\t')]
F=[0,1]
while F[-1]<max(numbers):
    F.append(F[-1]+F[-2])
with (p/'arithmetic-index.tsv').open('w') as o:
    print('integer\tprime_factorization\tZeckendorf_indices_F2_equals_1\tLegendre_symbol_mod_11',file=o)
    for n in numbers:
        m=n
        fac=' × '.join(str(d)+(f'^{e}' if e>1 else '') for d,e in S.factorint(n).items()) if n>1 else str(n)
        z=[]
        for i in range(len(F)-1,1,-1):
            if F[i]<=m:
                z.append(i)
                m-=F[i]
        assert not m and all(i-j>=2 for i,j in zip(z,z[1:]))
        print(n,fac,','.join(map(str,z)),int(S.legendre_symbol(n,11)),sep='\t',file=o)
