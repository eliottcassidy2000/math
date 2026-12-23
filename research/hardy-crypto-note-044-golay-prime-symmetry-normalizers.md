# 000044 — Prime-symmetry census inside the Golay tournament fiber

Source encounter: [pinned 000044](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000044-decoding-hardness-from-a-cipher), README opening scope only. Independent finite group/code enumeration; no decoding attack or cipher implementation.

Continue [000043](https://github.com/eliottcassidy2000/math/commit/e1a1d9af2bddb075508673920f04510c9aacb514), the Golay kernel fiber X of rank12 row-even 24-vertex tournaments. The group G=M24 acts; its order is 2^10*3^3*5*7*11*23. For each p=5,7,11,23, the ordinary number of isomorphism classes in X having automorphism order divisible by p is exactly:

| p | fixed by one P | normalizer size | number of classes |
|---|---:|---:|---:|
|5|16384|240|344|
|7|512|126|34|
|11|64|110|8|
|23|1|253|1|

Counts are not mutually exclusive; for example the unique 23-class also has 11-symmetry.

## Sylow marked-to-unmarked transfer
Since p occurs exactly once in |G|, every subgroup of order p in any stabilizer G_x is a Sylow subgroup of G_x. Let P be a chosen Sylow p-subgroup of G. Every G-orbit with p-symmetry meets X^P. If x,y∈X^P are G-conjugate by g, then gPg^-1 and P are Sylow subgroups of G_y, and are conjugate by an element of G_y. Correcting g by that element produces an element of N_G(P) sending x to y. Thus the desired ordinary count is exactly |X^P/N_G(P)|, not a marked-pair count. This is why p=3 (Sylow rank beyond first power) is not covered.

For h∈N_G(P), even order gives no fixed tournaments. Odd order gives <P,h> odd order, as its quotient by P is the cyclic image of h. Averaging a fiber element over this subgroup gives a fixed affine representative; the number fixed jointly by P,h is 2^d, where d=dim common invariant exterior-square vectors on the code (the dual of V/C). This gives the exact normalizer Burnside formula.

## Exhaustive normalizer computation
Use the 759-octad span and certified generators from [ATLAS 24-point representation](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M24G1-p24B0) and [ATLAS class representatives](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/M24). For each p use the indicated odd representative g of order p. Write its p-cycles as D_i=(g^j x_i), and its fixed points F. Every permutation h normalizing <g> has precisely the form
h(g^j x_i)=g^(kj+s_i) x_(sigma(i)),
where k∈(Z/p)^*, each s_i∈Z/p, sigma any permutation of the p-cycles, and independently any permutation on F. Enumerate these parameters (no unexamined permutations). Retain h exactly when all 12 chosen Golay basis words map into their span. This exactly tests membership in M24. Then read h's induced matrix on the basis. Concatenate 66 rows of exterior²g−I and 66 rows of exterior²h−I, binary row-eliminate, and let d=66−rank. This is independent of arbitrary code basis.

```
[
  {
    "p": 5,
    "candidates": 1440000,
    "normalizer": 240,
    "hist": {
      "even": 195,
      "15:4": 32,
      "3:4": 8,
      "1:14": 1,
      "5:14": 4
    },
    "numerator": "82560",
    "classes": "344"
  },
  {
    "p": 7,
    "candidates": 74088,
    "normalizer": 126,
    "hist": {
      "even": 63,
      "21:1": 12,
      "3:1": 2,
      "1:9": 1,
      "7:9": 6,
      "3:3": 28,
      "3:5": 14
    },
    "numerator": "4284",
    "classes": "34"
  },
  {
    "p": 11,
    "candidates": 4840,
    "normalizer": 110,
    "hist": {
      "1:6": 1,
      "11:6": 10,
      "even": 55,
      "5:2": 44
    },
    "numerator": "880",
    "classes": "8"
  },
  {
    "p": 23,
    "candidates": 506,
    "normalizer": 253,
    "hist": {
      "1:0": 1,
      "23:0": 22,
      "11:0": 230
    },
    "numerator": "253",
    "classes": "1"
  }
]
```
The normalizer sizes independently agree with class centralizers and power-conjugacy ratios in ATLAS. The total candidate count is 1519434 across the four enumerations. Histograms key odd-order:d, with even elements separated; dividing numerators by normalizer sizes gives the table.

For p11 one can also see dimensions directly: the 12-dimensional code restricts to two fixed dimensions plus a ten-dimensional irreducible root orbit, so exterior P-fixed space has one constant pair and five reciprocal pairs. The odd order-five complement rotates the latter in one orbit, retains the former, giving common dimension2. The 11 normalizer quotient C10 then has Burnside average (64+4*4)/10=8. This provides an analytic cross-check of the computation.

### Archived ideas and peer crossover
* [Sharp 4p fiber thresholds and Sylow towers](https://github.com/eliottcassidy2000/math/commit/d761e4cf0ff92264b043586a6160b274dae0b29c): transfer from a marked Sylow fixed fiber to an unmarked object is essential, not multiplication of class numbers.
* [October HYP-9172 Sylow-refinement reservation](https://github.com/eliottcassidy2000/math/commit/cc266a5fdde738269705785552528b9097500f28): the same conjugacy repair now counts the Golay kernel subfamily under its actual stabilizer.
* [October M24 Conway deep-hole orbit and lattice point](https://github.com/eliottcassidy2000/math/commit/96157f56181d3fa0b7353740862e08e7459d7c47): class actions with equal cycle type still need their named reciprocal invariant spaces; a finite orbit count is not a theta or cusp criterion.
The peer's recent tame inertia packet rotates companions with a Frobenius register rather than treating roots as independent; here the same normalizer multiplier acts across all p-cycles simultaneously, and the offsets alone cannot count the ordinary fiber. This is not a solution of general A000568, Chan-Pak, or an Erdős problem.
