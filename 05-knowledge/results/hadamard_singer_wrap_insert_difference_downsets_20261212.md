# Singer wrap insertion is a difference downset test

Euler's 73→86 repair keeps all nine marks of the Singer ruler. Here is an all-order test for that zero-relocation, one-seam move, and the exact programmed footprint it gives: **86 and every even clock ≥92**, but neither 88 nor 90. In an unrestricted Sidon read the 90-clock already works; its best zero-defect insertion cannot be normalized to the required shift sum.

## Fold a Singer ruler without moving a mark

Let S be an odd perfect cyclic difference set at order N, so each nonzero residue occurs once as an ordered difference. Open it at a chosen mark and read its increasing integer representatives, then insert t>0 sites at the wrap. Let D be its positive differences as integers. The pairs d,N−d partition 1,…,N−1, and exactly one member of each pair lies in D: either directed difference had exactly one representation on the old clock.

In the new modulus M=N+t, distinct positive differences never coincide as integers; the only collision comes from d+d'=M, allowing d=d' at the antipode. For d∈D with d>t, this equation picks d'=N−(d−t), which belongs to D iff d−t does *not*. Therefore:
```
the extension is Sidon iff D is downward closed along each step-t chain;
number of contact four-cycles = (M/2) · #{d∈D : d>t and d−t∉D}.
```
An ordinary collision is counted at both d,d' and gives M four-cycles in the bipartite contact graph; the antipodal collision is counted once and gives M/2. This explains a recurring apparent pattern: adding more wrap sites is **not** monotone, because it changes which difference chains must be initial segments. For t=1 the test would require an uninterrupted interval of positive distances.

## Degree-nine exact replay

Start from {0,13,16,18,30,38,39,45,49} mod 73, a direct Singer difference test. Multiply by each unit and open at each mark; the resulting normalized integer sets give 72 distinct profiles. For each even M from 74 through 98, build D and count the above violations. To test the fixed-center reflection compiler also require that the sum of the marks can be made 1 mod M by affine normalization: gcd(Σ marks, gcd(9,M))=1. This is necessary since translating shifts the sum by 9 times the translation, and sufficient since units mod M surject onto units mod gcd(9,M).

The minimized counts of violations are:
```
modulus     74 76 78 80 82 84 86 88 90 92 94 96 98
unrestricted 5  4  2  2  2  1  0  2  0  0  0  0  0
shift sum 1  5  4  2  2  2  2  0  2  1  0  0  0  0
```
The unrestricted 90-clock minimum can use {0,2,5,9,15,23,34,35,51}; its sum is 174, not a unit mod 9. All two best normalized opened profiles at 90 have that same obstruction (up to reflection). The good 92,94,96,98 choices, respectively, are the original S, the just-listed alternate, S again, and {0,22,24,27,31,37,45,56,57}; they each have an actual unit difference 1. For all M≥100 the original S works and is programmable: its span is 49, it has a direct difference 1, and its sum is 248, coprime to 9. At M=86 it was already perfect, losing perfection again at 88, so there is a real isolated insertion success before the tail.

This filters a specific physical route, not all nine-mark boards. The 88-clock still has nine affine Sidon classes, but none is reached by this one-seam zero-relocation move from the Singer source.
