# Five positive tetrahedral summands for more than 98% of cube roots

This extends [Hadamard's prime-cube and 169/187 atlas](https://github.com/eliottcassidy2000/math/blob/d97964502b37d48cff3a11334299d5cf1e1b5e9a/research/hadamard-pollock-affine-cubes-and-fcc-prime-shell.md). It is a density among cube roots, not among integer targets in general.

Write F(x)=(x³−x)/6. A row (d,r,A,B) gives (ds+r)³=Σ F(A_i s+B_i). For 0<r<d the same row gives residue d−r with B replaced by A−B: substitute −s−1 and use oddness of F. This is a witness bank, not an exhaustive classification. All rows including reflections have nonconstant indices at least 2 at every matching root n≥192; constants with F=0 are simply omitted.

In particular, the two mod-49 classes r=18,31 use just four positive tetrahedra. At r=18 their shifted indices are 47s+18 twice, 50s+18, 72s+26. At r=31 they are 47s+29 twice, 50s+32, 72s+46. All four indices are already positive in the shifted tetrahedral convention for s≥0.

```
d   r   A                B
14  0  1,1,14,19,19  -3,3,0,0,0
25  5  5,11,13,17,44  0,1,2,3,9
26  0  1,18,18,31,40  0,-1,1,0,0
26  13  3,3,16,37,37  0,3,8,18,19
33  0  3,23,23,37,52  0,-1,1,0,0
37  0  24,29,29,33,59  0,-1,1,0,0
37  2  8,20,33,48,53  0,0,1,3,3
41  15  7,7,25,34,71  2,2,8,13,26
43  2  24,38,48,53,53  2,2,3,2,2
43  8  17,17,26,53,67  3,3,5,9,13
43  16  24,38,48,53,53  10,14,17,20,20
49  18  0,47,47,50,72  0,18,18,18,26
51  6  26,27,50,52,79  2,3,6,7,9
51  15  4,17,34,36,89  1,4,11,11,26
54  24  26,26,43,60,85  11,11,18,27,38
57  0  3,3,8,48,100  -3,3,0,0,0
57  21  13,41,42,72,84  4,14,15,27,31
59  1  4,22,37,52,101  0,1,0,0,2
59  18  1,1,19,58,101  1,1,7,17,31
67  10  17,17,50,53,115  3,3,7,9,17
71  20  19,37,43,47,124  5,10,11,14,35
74  34  46,46,76,89,103  21,21,35,40,48
74  35  16,40,66,96,106  8,20,32,45,50
74  37  48,58,58,66,118  24,28,30,33,59
89  29  21,43,49,61,156  6,13,15,20,51
97  40  23,23,73,74,167  9,9,29,31,69
107  6  34,82,102,111,163  1,5,5,7,9
109  5  30,47,96,128,167  1,2,5,5,8
109  26  2,26,81,125,174  1,6,19,29,42
```
The finite slope-and-offset search used the weighted bound Σ A_i(B_i−A_i r/d)²=Σ A_i/3 to limit the offsets. For certification substitute every row into the four exact conditions Σ A³=6d³, Σ A²B=6d²r, Σ A(3B²−1)=18dr², Σ(B³−B)=6r³. These equalities were checked for all rows and each reflected row, including the zero slope at mod 49.

## Exact union certificate

Include all Hadamard rows, including mod 57. The following counts the complement: first condition on n mod 108, then the allowed lifts for the different group moduli are independent. Entries in each rule are covered residues. No giant composite period needs to be materialized.
```python
from fractions import Fraction
from math import prod
inner = [[3,[1,2]],[4,[2]],[9,[0]],[54,[24,30]]]
groups = [[11,[[11,[4,7]],[33,[0]]]],[17,[[17,[0,5,8,9,12]],[51,[6,45,15,36]]]],[19,[[57,[15,42]]]],[49,[[14,[0]],[49,[18,31]]]],[25,[[25,[5,20]]]],[13,[[26,[0,13]]]],[37,[[37,[0,2,35]],[74,[0,2,72,34,40,35,39,37]]]],[41,[[41,[15,26]]]],[43,[[43,[2,41,8,35,16,27]]]],[59,[[59,[1,58,18,41]]]],[67,[[67,[10,57]]]],[71,[[71,[20,51]]]],[89,[[89,[29,60]]]],[97,[[97,[40,57]]]],[107,[[107,[6,101]]]],[109,[[109,[5,104,26,83]]]]]
def hit(x, rr):
    return any(x % d in vals for d, vals in rr)
bad = sum(prod(sum(not hit(v+108*j, rr) for j in range(g))
               for g, rr in groups)
          for v in range(108) if not hit(v, inner))
certified = 1 - Fraction(bad, 108*prod(g for g, _ in groups))
assert certified == Fraction(832298687225020867, 846951249909052867)
```
This gives about 98.26996% of positive cube roots. Uncovered classes are not counterexamples.

## Transfers and scope

[Euler's square and triangular sections](https://github.com/eliottcassidy2000/math/blob/decfa3d8c85f5e9a6888f4f47e4d1dffcc8b60fc/research/euler-pollock-square-and-hexagonal-four-term-sections.md) keep a common pair-center chart and pay a binary norm cost. The affine rows shift all centers with the root and satisfy four polynomial moment constraints. This trades general target freedom for explicit addresses on the cube locus. [Shannon's FCC chart](https://github.com/eliottcassidy2000/math/blob/4b2f698cf2ce02014bad52d207dc6ce9de2bc51b/research/shannon-pollock-fcc-hadamard-markoff-local-image.md) keeps the trilinear correction that disappears in its planar sections. Here the offsets B similarly retain signed information not determined by the weighted quadratic condition. The grouping step is the same marked-lift discipline from the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): count actual unions of named lifts, without assuming independence at shared primes.
