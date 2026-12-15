# Synchronous Haar height runs at several primes do not glue the marked line

This combines the [single-prime iterated-log law](https://github.com/eliottcassidy2000/math/blob/86a4a63f76d77338736996cb964b7c9e262eeb56/research/haar_height_excursion_iterated_log_law_20261215.md) with the [conditional disk count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1e86c119bb4b03af532a189660ad8265cf620f61/notes/almost-sure-time-frequencies-for-the-haar-height-gallery.md). The separation between scalar synchronization and a common mark is the same question raised by the [paired-input gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01019f96310de195ce724557c9c1e7ce648812b6/notes/heraclitus-source-paired-label-gate-ferrers-one-digit-alias-20261215.md).

Fix a finite nonempty set of distinct primes S, put P=∏p∈S p, and sample c_p independently from Haar measure on ℤ_p, once per prime. Let Λ_(p,t) be the lattice x+c_p y≡0 mod p^t. A depth t is locally bad if its shortest vector has length at most ε_p p^(t/2), with 0<ε_p<p^(−1/4). Let M_S(N) be the longest run contained in [0,N] bad at every prime, measured in number of depths.

1. Almost surely, M_S(N)/log_P N → 2. In particular every finite set of the scalar height tests has arbitrarily long synchronous excursions even though the slopes are held fixed.
2. If |S|≥2, almost surely at every sufficiently large common bad depth the bad primitive lines cannot all be the same rational line. In fact this is true for each pair of primes. Here a primitive line contributes even if its actual short lattice vector is a prime-power multiple of its primitive generator.

The first result is a first-order joint law; it does not claim a joint iterated-log second term. Neither result assumes that an arithmetic slope is typical.

## Upper bound

At a prime p any consecutive bad depths have the same primitive line: both vectors lie in the earlier lattice and their determinant has absolute value at most ε_p²√p times its index, strictly smaller than the index. For a primitive generator w=(x,y), its shortest representative at depth t is p^max(t−a,0)w with a=v_p(x+c_p y). If it serves [t,t+r], then ||w||≤R=ε_p p^(t/2) and the right endpoint requires a≥(t+r)/2+log_p(||w||/ε_p). A primitive line with p|y has a=0 and never serves a bad depth, since ε_p<1. For all other lines the matching Haar cylinder has measure at most ε_p p^(−(t+r)/2)/||w||. Counting integer points in radial shells gives ∑_{0<||w||≤R}1/||w||≪R. Thus a given block costs O(p^(−r/2)) locally and O(P^(−r/2)) jointly. Union bound over starts and Borel–Cantelli at N=2^j, r=⌈(2+η)log_P N⌉, gives the upper bound. Monotonicity fills the dyadic gaps.

## Lower bound without resampling a slope

For a sufficient block event at start t, take any primitive w of norm at most R with p∤y and demand a≥t+⌈r/2⌉; then both endpoints and all intermediate depths are good witnesses to badness. At a fixed p all the corresponding cylinders are disjoint: two distinct qualifying lines would give independent vectors of lengths ≤R in a lattice of index at least p^t, impossible by the determinant bound.

Condition on the past prefix mod p^A, A<t, and let L be the shortest length in that prefix lattice. The conditional disk count in the linked note, for unoriented primitive lines with p∤y, is
```text
[3p/(π(p+1))] R²/p^A + O_p((R/L) log(2+R/L)).
```
Multiplication by the conditional mass p^(A−t−⌈r/2⌉) of each disjoint qualifying cylinder yields probability ≥c_p p^(−r/2) as soon as the disk error is smaller than half the main term.

Here is a deterministic grid on which that happens with summably high probability. At each dyadic N take starting depths t in [N/2,N−r] separated by C log N, with r=⌊(2−η)log_P N⌋ and fixed 0<η<2. Past results are measurable at A=s+⌈r/2⌉, where s is the preceding grid start (A=0 on the first trial). At any positive A, the one-depth union bound just proved, now using ε=N⁻², gives probability O_p(N⁻⁴) that L<N⁻²p^(A/2). On a good prefix the relative error is O(N³ p^(−(t−A)/2)), from R=ε_p p^(t/2) and log(2+R/L)=O(N). Choose C, once, large enough for every p; the ratio tends to zero. The A=0 first trial uses the same disk estimate in ℤ² or its usual primitive version.

The joint conditional probability is therefore at least c P^(−r/2) on a good vector of prefixes, since the Haar continuations at the different primes are conditionally independent. Iterate failure probabilities, charging the union of bad prefixes by O(N⁻³). There are ≫N/log N starts, so the probability of no qualifying run is at most exp(−c′ N^(η/2)/log N)+O(N⁻³), summable on this dyadic sequence. Borel–Cantelli, monotonicity, and a countable sequence η↓0 prove the lower bound for all N.

## Why no common mark survives despite the runs

For a single primitive line w to work at the same depth t at distinct p and q, the preceding cylinder bound with r=0 gives probability at most C(pq)^(−t/2)/||w||². It need only be summed over ||w||≤min(ε_p p^(t/2),ε_q q^(t/2)); the sum of 1/||w||² over integer points in this disk is O(1+t), by radial shells. The resulting probabilities are summable in t. Borel–Cantelli at every pair proves the claim. Thus timing alone is not evidence of a shared global line, even in a model where the timing is known to synchronize infinitely often. A proposed comparison could still transport *different* local marks through a common object; identifying them as that one primitive line is the extra hypothesis this test rules out.
