# Frobenius descent of the smallest-field Petersen projection centers

The [full Klein symmetry calculation](https://github.com/eliottcassidy2000/math/commit/d2300c41250659f84d42d3948e16c256f066aef1) gives 79 projective center classes over \(\mathbb F_{16}\) after five-label relabeling. Frobenius acts on those classes, even though no marked center exists over \(\mathbb F_2,\mathbb F_4,\mathbb F_8\). Its complete orbit structure is:
\[
\boxed{\quad 3\text{ fixed classes},\quad 2\text{ cycles of length }2,\quad 18\text{ cycles of length }4.\quad}
\]
Thus there are 23 classes if both relabeling and field automorphisms are allowed. Both singular classes are fixed by Frobenius; the 77 smooth classes contribute one fixed class, the two 2-cycles and the eighteen 4-cycles.

The fixed classes over the field of moduli do **not** hide an unmarked field-\(\mathbb F_2\) representative with all five labels unchanged. On both free fixed classes, the unique relabeling that matches Frobenius is a 4-cycle of the five labels. The pentagonal singular class has five such relabelings (a coset of its \(C_5\) stabilizer), all 4-cycles. On the two 2-cycles, matching \(\mathrm{Frob}^2\) needs, respectively, a transposition or a double transposition. This describes the obstruction to remembering a fixed set of labels in an otherwise descending chart.

## Exact finite certificate

Use \(\mathbb F_{16}=\mathbb F_2[\alpha]/(\alpha^4+\alpha+1)\), encoded by binary polynomial coefficients. The order of Plücker coordinates is \(12,13,14,23,24,34\). For orientation the two singular orbit representatives from the enumeration are
\[
(1,7,13,10,3,2)\quad\text{(free)},\qquad
(1,5,10,12,4,6)\quad\text{(pentagonal)}.
\]
The enumeration is only of projective bivectors, not of arbitrary ten-label tuples:

~~~text
points := (e_i + e_j for 1 <= i < j <= 5), e_5 := 0
seams := (p ∧ q for distinct points p,q), deduplicate if desired
pool := {}
for first nonzero coordinate f in 0,...,5:
    for each suffix in F_16^(5-f):
        v := (f zeros, 1, suffix)
        keep v iff v_12 v_34 + v_13 v_24 + v_14 v_23 = 0
                   and v ∧ S != 0 for every S in seams
        mark singular iff the sum of its six coordinates is zero
for v in pool not yet assigned:
    take closure using the induced wedge-square actions of (12),(12345)
    normalize each vector by its first nonzero coordinate
    assign every vector in that closure the same orbit index
let Frob send each orbit representative to its coordinatewise square
decompose the induced permutation of orbit indices into cycles
for each cycle length d and representative v:
    record all sigma in S_5 with sigma(v)=Frob^d(v), projectively
~~~

The action uses \(e_i\mapsto e_{\sigma(i)}+e_{\sigma(5)}\). The first pass gives exactly 9,384 vectors, as required by the [full center count](https://github.com/eliottcassidy2000/math/commit/0793d3e8a95b7c367cdd44ea45c7174134de6321). The following counts are of cycles of orbit indices (not individual centers):

| Stratum | Frobenius cycle length | Relabeling at that return | Cycles |
|---|---:|---|---:|
| smooth, free | 4 | identity | 18 |
| smooth, free | 2 | transposition | 1 |
| smooth, free | 2 | double transposition | 1 |
| smooth, free | 1 | 4-cycle | 1 |
| singular, free | 1 | 4-cycle | 1 |
| singular, \(C_5\) | 1 | five 4-cycles | 1 |

For the pentagonal entry there is also a structural reason: Frobenius squares the primitive fifth-root eigenspace character. The normalizer of the stabilizing 5-cycle implements this squaring by the multiplier 2 on the five cyclic labels. It fixes one label and cycles the other four; its full coset modulo the pentagon gives the five possible relabelings. This is a marked descent phenomenon: the orbit and its characteristic-two singularity can be invariant under squaring without an individual labeled center descending.
