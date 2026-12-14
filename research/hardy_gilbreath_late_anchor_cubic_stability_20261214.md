# Rigidity at the exact cubic-scale late-bank optimum

[Hadamard's clipped dual and complete-mixability construction](https://github.com/eliottcassidy2000/math/blob/9769ec272a53f96701b60414a831608c72db806f/research/gilbreath_late_anchor_exact_cubic_constant_complete_mixability_20261214.md) give the exact saving. The same dual proves a stability statement about **all** nearly optimal banks, not just that construction.

Use the same notation: x=P^(1/3), N=π(x), a>0 the positive solution of (1−a)e^(3a)=1+2a, s=e^(−2a) and t=e^a. Tag a factor by u=log(p/x) as low (u<−2a), middle (−2a≤u≤a), or high (u>a). For each fixed η>0 and any bank within o(N) of optimum, assign each eligible prime to one anchor containing it and delete duplicates and ineligible factors. Then, outside o(N) bins and o(N) assigned factors:

* Every pair is high–high.
* Every triple is either low–high–high, or middle–middle–middle with product between e^(−η)P and P.
* There are (s+o(1))N low–high–high triples and ((t−s)/3+o(1))N middle triples. Thus (2s+o(1))N high factors are consumed by the low triples. This does not require those high factors to be the very first high ranks.

**Proof.** Regard the bank as a partition after dropping empty anchors, an operation that does not increase its size. Bins containing at least four factors use a prime ≤P^(1/4); there are o(N) of these bins and their total size is O(π(P^(1/4))log P)=o(N). For all remaining bins let the nonnegative defect be 1−sum w(u), where w(u)=(clip(u,−2a,a)+2a)/(6a). The optimum and the dual lower bound differ by o(N); removing the exceptional bins costs only o(N) in either count or weight. Hence the sum of remaining defects is o(N).

Fix a small margin ρ>0. The prime number theorem puts only O(ρN)+o(N) factors in the two margin intervals around the cutoffs, and the corresponding small bins consume at most three times as many factors. Off the margins a singleton has defect at least 1/2, and a pair with any nonhigh entry has defect at least ρ/(6a). A triple with a low entry is described by clipping that entry to −2a: the two other clipped coordinates are at most a, and unless both are high the defect is at least ρ/(6a). For a triple with no low entry the defect is exactly
```
( log(P/product of its primes) + sum of (u−a)_+ )/(6a).
```
If a high entry is present away from the margin, or the product is below e^(−η)P, this is bounded below by a positive constant. Thus for fixed margins only o(N) bins fail, apart from O(ρN) margin bins. Let ρ tend to zero to obtain the stated o(N) exceptional count, then obtain the two triple counts by counting the available low and middle factors. For example, removing all near-saturated middle triples loses a fixed positive multiple of N in the optimum, not just a finite rounding term.

**Scope.** The conclusion is not rigidity of the actual matching or of the high-rank distribution, and does not concern the universal distinct-incidence bank. It characterizes saturation in the optimal all-factor late bank, not factor acquisition or live Gilbreath hot marks.
