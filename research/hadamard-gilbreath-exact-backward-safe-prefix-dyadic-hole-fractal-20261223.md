# Lap 90: full backward safe-extension geometry and a dyadic fractal of holes

Cursor 000029-pke-from-noisy-3xor; operational source excluded. Independent Gilbreath finite arithmetic. Three roots: [weighted Ferrers carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [Catalan support and theta](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-support-minimum-degree-and-oriented-theta.md), [multiple field clock partition](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-exact-multiple-field-clock-partition-degree.md).

For ANY nonnegative safe prefix a=(1,a_1,…,a_(t−1)) (all left boundary values 0 or1), let b_j=D^j(a)_(t−1−j) be its right diagonal. Extending by U runs the outlier characteristic v_0=U, v_(j+1)=|v_j−b_j|. Thus the EXACT safe next-entry set S(a) is calculated backward from S={0,1}: for j=t−1 down to0 replace S by {b_j+s:s∈S} ∪ {b_j−s:s∈S,s≤b_j}. This transports all holes and no sign choice is guessed. If every b_j≤1+sum later b, inverse images remain intervals and S=[0,1+sum b]. The ternary background in lap89 achieves the latter by a different forward shield. In general some values below the upper endpoint are forbidden. The largest safe U is always 1+sum b (take all positive inverse choices).

Universal dyadic bound: for any safe prefix, D^j(a)_i≤2^i for all defined cells. The i=0 boundary is ≤1, and D^j(a)_(i+1)≤D^j(a)_i+D^(j+1)(a)_i proves induction. Hence b_j≤2^(t−1−j), sum b≤2^t−1, and every safe next entry U≤2^t. Sharp simultaneously: prefix (1,2,4,…,2^(t−1)) has every difference row the same increasing powers, right diagonal decreasing powers, and S=[0,2^t] by reverse interval growth. This is an exact cutoff on the integer search, not a bound on actual prime gaps unless Gilbreath already holds for those prefixes.

## One-unit perturbation creates a growing hole family

For t≥3 choose the safe prefix (1,2,4,…,2^(t−2),2^(t−1)−1). Its right diagonal is exactly b_j=2^(t−1−j)−1 (subtract the previous power diagonal), ending at zero. The safe set satisfies
  S_3=[1,5];   S_t=(2^(t−1)−1−S_(t−1)) ∪ (2^(t−1)−1+S_(t−1)).
These two reflected copies are disjoint and positive: max S_(t−1)=2^(t−1)−t+1 is strictly below the center. Induction gives min S_t=t−2, max S_t=2^t−t, and S_t consists of exactly 2^(t−3) disjoint intervals of five consecutive integers. The new central hole has length 2t−7 at t≥4; all earlier holes are copied twice. Thus hole lengths 1,3,…,2t−7 have multiplicities 2^(t−4),2^(t−5),…,1, plus t−2 forbidden leading entries. A single lowered input cell in the extremal powers prefix changes the extension set from a solid interval to a reflected finite fractal with safe proportion approaching 5/8. This is exact and explains the cutoff need for a marked hole register.

## Uncapped census of finite safe prefixes
Using the exact inverse-set algorithm gives
|prefix length|safe prefixes|largest next menu|largest #holes below upper endpoint among prefixes|
|--:|--:|--:|--:|
|1|1|3|0|
|2|3|5|0|
|3|11|9|1|
|4|55|17|3|
|5|393|33|8|
|6|4053|65|24|
|7|60827|129|61|
No imposed raw-value cap was used. The maximum new entry and maximum next menu are reached by the exact powers prefix as proved above. These are synthetic all-integer safe prefixes, not a prime-tuple theorem. Shannon's mixed-face sidecar offers the analogous lesson that retaining the named gap is essential even when the exterior bound is exact.
