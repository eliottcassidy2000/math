# A logarithmic reverse-product strip for the three-core grammar

Archive draw S217, using the literal [three-core formula and constants](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session216_overnight_constructions_20261107/three-core/PROOF.md). This reorganizes the exact arithmetic, but does not prove eventual occupancy or Chan–Pak.

Write rev_n(z) for n-place bit reversal. Let δ_n(z)=z rev_n(z)/2^n−f(z) for the digit function f of the grammar. Decompose the ones into consecutive runs of lengths L. Then
```
δ_n(z) = Σ_runs 2^(−L) + Σ_(j<i in different runs) x_i x_j 2^(j−i−1).
```
Indeed the reversal product includes all ordered pairs, and f retains the growing half plus one for each adjacent 11. Within one run the remaining triangle sums to L−1+2^(−L), so subtracting its L−1 adjacencies leaves the first sum. In particular δ≥0. Also δ≤3/4 times the number of runs: charge the remaining triangle to its later bit; a run continuation is charged at most one and pays one adjacency, while a run start is charged at most 1/2+1/4.

For a legal prefix p of length a and suffix r of length b, put
```
P = q p + A + h r/2^b
B = 2^(b+1) − rev_b(r)
C = G + h rev_a(p)/2^a
```
with zero reversal of the empty word. Then the exact height expression from (4) is
```
H = P (B−C/q) + (A+h r/2^b) C/q
    + h−T−(p mod 2)S0−E first_b(r)
    + h(δ_a(p)+δ_b(r)).
```
Substitute the two definitions of δ into (4). The term h(2r−f(r)) combines with (qp+A)B, and subtracting pC completes the factorization. The core constants are fixed. Thus every grammar height lies between the adjusted rational product minus a fixed constant and that product plus O(1+number of ones-runs in both words). In particular the additive error is O(log H), uniformly even at unbalanced splits, by the source bound 2^b(qp+A)≤H−h and strong prefix legality. This is not a factorization into integers: replacing the rational readouts with ordinary divisors would lose essential information.

A recipe-weighted check on the coarse scale follows independently. For total padding n=a+b, choose uniformly among all legal recipes. Except for an O(1/n) boundary split, each cut and positive prefix split has the same number 2^(n−1) of recipes. The normalized height H/2^n tends to the mixture with weights 1/5 and 4/5 of 32UV and 84UV, for independent U uniform on [1/2,1], V uniform on [1,2]. The error in Kolmogorov distance is O(1/n): for a,b both long couple p/2^a and 2−rev_b(r)/2^b to the two continuous uniforms and use the bounded-density product law; the uniform error per split is O(2^(−a)+2^(−b)), which sums to O(1). The unscaled product has density 2 log(2z) on [1/2,1] and 2 log(2/z) on [1,2]. This weights recipes with multiplicity, and does not certify a single new target height.

Exact integer replay, clearing denominators by q·2^(a+b), matched the original formula on all 406,531 legal recipes with total padding at most 9. The run formula was separately checked by enumerating each cross-run pair. The surviving inverse question is whether the forward and reverse dyadic coordinates can be controlled together at logarithmic accuracy around each target.
