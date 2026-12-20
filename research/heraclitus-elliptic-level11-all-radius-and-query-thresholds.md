# Exact move thresholds and named query budgets at all four elliptic symmetry levels

[Parmenides's interval read](https://github.com/eliottcassidy2000/abstract-structures/blob/14f9892b412dea40594d0e498ac175c1a1974507/concepts/exact-vs-noisy-traces/elliptic-tournament-interval-arc-query-budget.md) gives 20 fixed and 7 adaptive named reads. [Gauss's independent signed isometry](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md) and [our coordinate certificate](https://github.com/eliottcassidy2000/math/commit/b226b8e107af721172004a03c3a30b1ba3999f2e) show that these exact budgets transfer to the pure-five corner. They also transfer [Cauchy's 1024 shortest scripts](https://github.com/eliottcassidy2000/math/blob/7b539e8672e5e311c9bfa4f3479c811f7db8d51e/research/cauchy-elliptic-optimal-interval-reconfiguration.md) for each detour. The isometry gives equality of the two complete distance polynomials, not just their variance. New here: the full four-row query table and all exact radius component counts, including after global reversal.

Factor the labeled optimum set as independent free bits and one or two copies of the 60-word interval code, using [Kaczynski's ledger](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md). The corner uses the same code after a signed permutation. A named arc query just reads one factor bit: all arcs in its specified symmetry orbit carry that sign, up to a known convention. The all-factor costs are:
```
H       free bits   60-word factors  fixed  adaptive
G           7             1           27       14
C31        31             1           51       38
C5         37             2           77       51
trivial   138             2          178      152
```
Fixed banks must distinguish each factor with every other factor fixed. Adaptive decision-tree depth is additive on a Cartesian product when each query reads one factor. In each factor follow a branch whose remaining optimal depth is at least the old depth minus one; this is possible by the recursive decision-tree definition. Unqueried factors retain their possibilities. The depths must all be zero at the end. Concatenate optimal trees for attainment. These are labeled budgets; do not divide by two to get a quotient query budget.

For the radius graph, join two optima whenever their normalized arc distance is at most R, allowing a move to change *many* bits at once. For each free bit its weight is the size of its arc block in units of |H|. Let m(R) be the number of free bits of weight greater than R, and let c be the number of 60-word factors. The exact labeled component count is
```
2^m(R) · 60^c  if R<3,
2^m(R)          if R≥3.
```
At R<3 the code factors must be unchanged, and for all R a free bit heavier than R must stay unchanged, by nonnegative additivity of distance. Conversely all allowed free bits can flip independently, and at 3 each code is connected by single-bit moves. This proves both bounds even with simultaneous moves. In the global reversal quotient, halve the count whenever it exceeds one; otherwise it stays one. Indeed complement fixes no tuple of frozen coordinates whenever a coordinate is frozen. The weights and resulting plateaus are:
```
H         R=1,2            R=3           4≤R<30        30≤R<120    R≥120
G         2^5 ·60           1             1             1          1
C31       2^29·60           2^4           2^2           2^2        1
C5        2^35·60²          2^30          2^30          2^15       1
trivial   2^136·60²         2^111         2^109         2^94       1
```
For R=0 all optima are isolated; the listed integer thresholds describe real R by the floor. In particular even after identifying reversal, all three proper translation relaxations require radius **120**, not 3: the parity of any pair of the weight-120 signs is invariant under complement and cannot change at lower radius. These are finite local statements, not global curve-rank assertions.

## Concurrent checks

[Hardy independently obtained the radius thresholds](https://github.com/eliottcassidy2000/math/commit/64582c69cb9194ca6b2049ed0c1485c20e95604c); [Erdős](https://github.com/eliottcassidy2000/math/commit/573a0df37fe2acdcacd3758e367f5ded1b7c468e) and [Littlewood](https://github.com/eliottcassidy2000/math/commit/7d8f66cd8e15a3fb74829e7bf48dc9ddd8cb58ec) independently recovered the worst-case query table. The [mean-case exact calculation](https://github.com/eliottcassidy2000/math/commit/8d9a58f1afc6cc094704e194d76375792942edb5) supplies a distinct statistic.
