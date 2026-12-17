# A sparse admissible prime shape needs only log CRT modulus (1+o(1)) times its span

The [small-wheel then individual guard construction](https://github.com/eliottcassidy2000/math/blob/6b04cfe5d0c9a81074ee5a14669d44b3641aafde/research/admissible-prime-shape-selberg-guard-linear-log-modulus.md) achieves log M≤(2+o(1))L for any admissible shape in [0,L]. For shapes with O(√L) selected sites the factor **2 improves to 1**. More generally fix 0≤α<1 and a bound |H|=O(L^α) for an admissible set H⊂[0,L]∩Z. Put β=max(1/2,α). There is a CRT class C mod M with
```
log M ≤ (2β+o(1)) L
```
such that no prime dividing M divides any selected position C+h, and every unselected position C+x has a designated prime divisor of M. For sufficiently large starts in the class, all those unselected positions are composite. The o(1) is uniform under the fixed cardinality bound. For the fully admissible 5/4 opening shapes this saves the linear factor in span and gives log M≤(5/4+o(1))N². It neither locates a first prime start nor proves any unconditional occurrence.

## Stage 1: a small fixed wheel

Use the linked Selberg bound with primes up to z=floor(√L/log L). For each prime choose a phase avoiding H, with no assumption on how the phases are selected. At most (2+o(1))L/log L unselected sites survive, uniformly over the chosen wheel. Its log modulus is o(L).

## Stage 2: average only over allowed medium-prime phases

Use all primes in (Z,W], where Z=L^β(log L)² and W=L/(log L)². For large L this interval is nonempty because β<1. The primes in it are disjoint from the first wheel. For each, choose uniformly and independently among those starting residues that avoid the selected set H. This is just a probabilistic existence proof for a CRT choice; it assumes nothing about random behavior of actual primes in short intervals.

Fix an unselected survivor x. A medium prime is **blocked for x** when x is congruent to some selected h modulo that prime. Such a prime divides a nonzero integer x−h of absolute value at most L. Since every medium prime is greater than √L, each difference x−h can contribute at most one blocked medium prime. Thus x has at most |H| blocked medium primes, and the loss in the logarithm of its survival probability from discarding all those tests is O(|H|/Z)=o(1), uniformly in x.

For each unblocked p, the unique starting residue that covers x is among the allowed choices. Its probability is 1/(p−|H mod p|)≥1/p. Hence the survival probability of any fixed x, conditional on the first wheel, is at most
```
(1+o(1)) ∏_(Z<p≤W) (1−1/p) = β+o(1).
```
For the last step, partial summation from the prime number theorem gives Σ_(Z<p≤W)1/p = log(log W/log Z)+o(1); the sum of the squared reciprocals tends to zero and log Z/log W tends to β. An expectation bound now gives one compatible selection of medium-prime phases with at most (2β+o(1))L/log L surviving unselected sites. Crucially, the phase for a given prime is selected once for the entire shape, not independently for its skipped sites.

## Stage 3: assign guards only to the remaining survivors

The second wheel costs at most θ(W)=o(L) in log modulus. As before, assign each surviving unselected site a different guard prime in (L,4L], of which there are enough by the prime number theorem. A prime greater than L cannot hit a selected site in the same CRT phase. The guards cost at most (2β+o(1))L, and all three sets of primes are disjoint. CRT gives the required starting phase.

The selected linear forms on the resulting progression remain admissible: a prime dividing M has been explicitly kept away from all selected sites, and for other primes multiplication by M is invertible, so admissibility is inherited from H. Only the prime-tuples conjecture would make all selected sites prime simultaneously. The modulus is a phase cost, not a bound on the first realization and not on the fixed Gilbreath wall.

This distinction is complementary to the [near-optimal opening rarity bound](https://github.com/eliottcassidy2000/math/blob/78465104caa94b28f83af2ddce353934e846cfef/research/gilbreath-near-optimal-opening-prime-wheel-rarity.md): sparse marked differences make most medium primes available for covering any one skipped site, but still do not force a prime on any selected site.

## A deterministic phase choice with the same bound

The averaging step also gives an algorithm without searching the full CRT modulus. For each currently surviving site x, keep its weight w_x equal to its exact survival probability over the medium primes *after* the current prime p. At p, among allowed coverable residue classes, choose a class whose surviving sites have the largest sum of w_x. This maximizes the amount removed from the conditional expected survivor count. Since the average over all admissible classes is precisely the previous expectation, the maximal removal cannot increase that expectation. Blocked sites contribute the same amount regardless of the choice. At the end, the conditional expectation is the actual survivor count and is at most the original bound. This works with rational weights and retains the same asymptotic log-modulus estimate.
