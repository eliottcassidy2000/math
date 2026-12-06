import cmath
from math import pi, sqrt
from itertools import permutations

def check(ok):
    if not ok: raise ValueError("failed check")

for k in (1,4,-2):
    ds=[]
    for step in range(241):
        t=2*pi*step/240
        z=[cmath.exp(1j*(k*t+2*pi*j)/3) for j in range(3)]
        s=[1+v.real/2 for v in z]
        a=[1+v.imag/2 for v in z]
        b=[v/u for u,v in zip(s,a)]
        r=[sqrt(b[j]*b[j-1]/b[(j+1)%3]) for j in range(3)]
        arcs={(3,j):s[j] for j in range(3)}
        arcs.update({(j,(j+1)%3):r[j] for j in range(3)})
        paths=[p for p in permutations(range(4))
               if all((i,j) in arcs for i,j in zip(p,p[1:]))]
        check(len(paths)==3)
        from math import prod
        for p in paths:
            check(abs(prod(arcs[i,j] for i,j in zip(p,p[1:]))-a[p[1]])<1e-10)
        check(abs(sum(a)-3)<1e-10 and abs(sum(s)-3)<1e-10)
        q=-prod(z)
        ds.append(-27*q*q)
    winding=sum(cmath.phase(y/x) for x,y in zip(ds,ds[1:]))/(2*pi)
    check(abs(winding-2*k)<1e-10)
    check(k%3==1)
print("PASS: positive weights, fixed Hamilton total, identical endpoint permutation, distinct windings")
