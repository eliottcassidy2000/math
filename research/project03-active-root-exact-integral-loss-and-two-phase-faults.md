# Exact integral digit loss for sparse shifted packets

The [active-root recovery](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e355a675d3a8cd586e78d8bfea5e0c8d5dfd50fe/notes/project03-shifted-packets-active-root-recovery.md) concerns exact reads after the index change. The [fault-robust bank](https://github.com/eliottcassidy2000/math/blob/7b48dbcd6316652252562f1620d0a44022f0ab5a/research/project03-fault-tolerant-shifted-active-roots.md) adds puncturing. In the same marked index frame one can price the **integral precision itself**, and for two unit roots one can price uniform precision and faults jointly.

## The optimal integral loss, even with arbitrarily many later shifts

Let R be a DVR with uniformizer π, valuation v(π)=1, and a finite alphabet of D distinct integral nodes α_i. A packet has at most b nonzero integral weights X_i and its normalized phase t reads M_t=Σ_i X_i α_i^t for t≥0. Weights may also be polynomials, with precision interpreted coefficientwise. Put m=min(D,2b) and
```
L = max_{i, |S|=m, i in S}  sum_{j in S, j≠i} v(α_i−α_j).
```
Thus L is the largest sum of the m−1 nearest collision depths around one named node. To recover weights modulo π^k, k≥1, **m consecutive shifts starting at 0 at precision k+L suffice**. In the unrestricted integral sparse model, even **all** nonnegative shifts at precision k+L−1 can fail.

Indeed any difference has support S of size ≤m. Pad it as needed to size m. Its first m moment values determine a linear functional on polynomials of degree <m. Apply that functional to the Lagrange polynomial
```
Q_i(Z) = product_(j≠i in S) (Z−α_j) / product_(j≠i in S) (α_i−α_j).
```
The numerator has integral coefficients, so precision k+L yields the stated recovery for each i. For sharpness choose a maximizing S and take the coefficient vector
```
z_i = π^L / product_(j≠i in S) (α_i−α_j).
```
Every entry is integral and some is a unit. The first m−1 moments vanish, and moment m−1 is π^L, by comparing the leading coefficients of the interpolants to powers Z^t. All later moments stay divisible by π^L: the monic integral recurrence given by the product (Z−α_i) expresses them using the first m values. Multiplication by π^(k−1), then splitting the support between two size-b packets, gives the collision. If all α_i are units, the recurrence can also run backwards integrally, so allowing negative phases cannot remove the loss.

For distinct reductions the loss is zero. With unit nodes above one shared L₀th power and residue characteristic p not dividing L₀, distinct ratios cannot reduce to 1 (expand (1+π^a u)^L₀), so the zero-loss case applies. Common nonunit valuation or p-primary collisions need not be lossless. No shift can recover the identity of an inactive original generator beyond a supplied alphabet.

The result prices **already reindexed** reads. If the raw polynomial is only known modulo π^N and is reindexed by (Y−t)/L₀, a generic degree bound d gives an additional d·v(L₀) loss by substitution. This is an upper accounting, not a claim that the sum is sharp jointly across original phase polynomials. For example, one root and sufficiently many distinct unit-separated t allow interpolation from raw constant terms P(t) after normalization; those reads avoid dividing by L₀ at all. This distinction is exactly why the source's frame and its determinant should be kept separate.

## Two unit nodes: sharp fixed faults at optimal precision

Let ρ=α₂/α₁ and λ=v(ρ−1), and read phases modulo π^(k+λ). Normalize each row by the unit α₁^t. Partition the allowed phases as follows:
- If λ=0, use the class of the residue of ρ^t, i.e. t modulo the multiplicative order of the residue ρ.
- If λ>0, use t modulo the residue characteristic p, since (ρ^t−1)/π^λ reduces to t·((ρ−1)/π^λ).

Two phases in different classes have normalized determinant of valuation exactly λ and determine both weights modulo π^k. For any one class, all its rows agree modulo π^(λ+1) after subtracting the corresponding value ρ^(t₀) of the second column. Thus the difference π^(k−1)(−ρ^(t₀),1) is invisible on that entire class at the measured precision but is visible in the requested weights.

With e wrong phase replies and z erased, a fixed bank of n phases therefore succeeds **iff**
```
n − (largest number of selected phases in any one class) ≥ 2e+z+1.
```
Necessity uses the one-class collision and splits its discrepant surviving replies between the two lie budgets. Sufficiency follows because any false output class and correct output class cannot agree on two phases from different classes; the disjoint fault balls of distinct output classes give a decoder. With U≥2 usable classes and repetition allowed, balancing gives exact fixed cost ceil(U(2e+z+1)/(U−1)). With only fresh physical phases, simply impose the actual class capacities in this same inequality. In particular α,−α have two classes in either odd or even residue characteristic; they cost 4e+2z+2 fixed, with zero precision loss in odd residue characteristic and loss v(2) in residue characteristic two.

## Exactly two classes: adaptive recovery with repeats

The exact adaptive cost is **3e+2+z**, not merely a one-reference bound. Query one representative until an answer value occurs e+1 times. It is correct. Committing that value reveals how many wrong replies were spent there; let f be the remaining budget. Query the other representative until an answer occurs f+1 times. One erasure simply consumes an extra read. If a errors were spent in the first stage and b in the second, the number of non-erased reads is (e+1+a)+(e−a+1+b)=2e+2+b≤3e+2. The two representatives recover the weights at optimal precision.

For the matching lower bound restrict inputs to the two-class residue experiment. If λ=0 take both weights in π^(k−1) times a residue digit. If λ>0 take X₂=π^(k−1)v and X₁=−π^(k−1)v+π^(k+λ−1)u. After normalization, every value is then one of two independently variable residue symbols in the final measured digit. Changing either symbol changes the requested output (for λ>0 it changes v). Erase the first z replies, then give zeros until immediately before the last of the two classes would reach e+1 successes. This common prefix has length at least 2(e+1)−1 and permits a competing input supported on only that last class in the two-symbol experiment. Give its truthful answers on the next e queries; both inputs still fit. At least one more read is necessary. This does not prove a fresh-phase adaptive formula if individual class copies are bounded.

Archive parallels: [the Prony carry splitter](https://github.com/eliottcassidy2000/math/commit/ab30502ddcd54fae89edffdb0666f7cc708b809a) keeps amplitude and node choice separate; [the mixed carry phase bank](https://github.com/eliottcassidy2000/math/blob/6ddaed50044066ddac53ccf481bea8479342a257/05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md) records phase classes rather than counting repeated equivalent reports as new directions; [first transverse seam rank](https://github.com/eliottcassidy2000/math/blob/ab361a8a41b9dc7b003a409764fe47270a7271d9/research/project11-transverse-signed-seam-exact-first-digit-budget.md) similarly distinguishes number of physical reads from the valuation of their separation. The theorem concerns reindexed active packets, not an assertion that the released proof performs these reads.

## Residue-tree form and the full-order Smith check

For a fixed root i, let n_i(a) be the number of candidate nodes congruent to α_i modulo π^a. Sorting neighbor collision depths gives the identity
```
L = max_i sum_{a≥1} min(m−1,n_i(a)−1).
```
So the sparse precision loss is a single truncated path through the common residue tree, not a scan of subset discriminants or a sum over the whole tree. At m=D, this is the largest local Smith exponent for inversion of the full square Vandermonde. The inverse denominators above are exactly the local valuations of the least common multiple of the individual impulse denominators; compare [Hadamard's trace-dual order formulation and equal-discriminant counterexample](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d990a2691d22610529a41849727e1aba10e5cc03/notes/project03-impulse-denominator-smith-invariant.md). The sparse analogue simply truncates each residue cluster contribution at m−1. For m=2 it retains the deepest collision of a pair, not the total discriminant.

The scalar opposite-root case of the adaptive two-class cost was also independently [derived in the exact packet model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c2f96232ae4e3d4b7e9e71f746aa66df8e1c52d3/notes/project03-parity-packets-adaptive-faults.md), which additionally treats the exactly one-active-root promise; the bound here allows both weights and includes arbitrary unit ratios with precisely two effective phase classes at optimal integral precision.
