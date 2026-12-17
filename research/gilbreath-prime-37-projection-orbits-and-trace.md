# The four clean projection orbits of the 37-clock

The [nine-bit construction](https://github.com/eliottcassidy2000/math/blob/35dc82992bdc584e1b274030b123fc946877355f/research/gilbreath-prime-37-sharp-nine-parity-bits-via-missing-cubic-coset.md) has **148 normalized projections** with no zero output on the occupied directions and with a missing cubic class. They form **four orbits under the 37 rotations, or two under rotations and Frobenius**. Every one has sorted cubic counts (0,18,19). Exactly 37 other projections miss a nonzero class, but all 37 erase a direction. They form the single trace orbit. The counts classify this projection construction, not all optimal binary kernels.

## Why the trace orbit is forced

More generally, assume 2 generates the units modulo an odd prime p. Put q=2^((p−1)/2), K=F_q, F=F_(q²), ζ of order p, λ=1+ζ, H=⟨ζ,λ⟩ and C=H∩K*. The subgroup H is a union of the p cosets ζ^i C. For i≠0, the relative trace is

    Tr(ζ^i)=ζ^i+ζ^(−i)=ζ^(−i)(1+ζ^(2i)) ∈ C.

Indeed 1+ζ^(2i) is a Frobenius conjugate of λ. Thus trace sends the whole occupied subgroup to C∪{0}, with exactly p−1 preimages for each nonzero element of C and |C| preimages of zero. A K-linear map F→K up to output scaling is specified by its kernel direction. A map erases an occupied direction exactly when it lies in the rotation orbit of trace, whose kernel is K. This explains the entire singular class in the census and shows why its apparently stronger color compression is unusable as a parity read.

## Reproducible census

Use the field presentation and multiplication from the linked nine-bit construction. The following Python code goes directly after its replay. Binary field products at each slope are enumerated in 18 doubling blocks. The projective point at infinity is the functional returning the θ coefficient. Positive-depth parity requirements do not enter the loop separately because they have already been reduced to avoiding H.

```python
from collections import Counter
tag = bytearray(q)
x = 1
for i in range(q-1):
    tag[x] = 1 + i % 3
    x = m(x,2)
tab = [bytearray(q+1) for _ in range(4)]
u = (1,0)
for i in range(37):
    a,b = u
    products = [0]
    for j in range(18):
        delta = m(1 << j,b)
        products += [v ^ delta for v in products]
    for c,v in enumerate(products):
        tab[tag[a ^ v]][c] += 1
    tab[tag[b]][q] += 1
    u = M(u,z)
missing = []
for c in range(q+1):
    row = tuple(t[c] for t in tab)
    if min(row[1:]) == 0:
        missing.append((c,row))
assert Counter((r[0],*sorted(r[1:])) for c,r in missing) == {
    (0,0,18,19):148, (1,0,0,36):37}
def quotient(a,b):
    return m(a,Pw((b,0),q-2)[0]) if b else q
def Z(c):
    e,f = (1,0) if c==q else (c,1)
    a,b = M((e,f),z)
    return quotient(a,b)
def Frobenius(c):
    return q if c==q else m(c,c)^2048
todo = dict(missing)
orbits = []
while todo:
    c = min(todo)
    orbit = set()
    while c not in orbit:
        orbit.add(c)
        del todo[c]
        c = Z(c)
    assert len(orbit) == 37
    orbits.append(orbit)
assert [min(o) for o in orbits] == [10782,10783,13134,18072,18073]
assert [next(i for i,v in enumerate(orbits) if Frobenius(min(o)) in v)
        for o in orbits] == [4,3,2,0,1]
```

This gives a concrete gluing distinction: extreme concentration on one color is not always helpful. The canonical projection has it but erases a whole direction. The four clean orbits retain every occupied direction and discard only a missing color. This is an auxiliary Gilbreath register classification, not a prime-gap height estimate.
