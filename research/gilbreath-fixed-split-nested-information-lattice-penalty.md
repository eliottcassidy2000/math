# Fixed split fractions: the exact lattice penalty for nested information loss

Consider the [nested interval-output information-loss problem](https://github.com/eliottcassidy2000/math/blob/92a032d96dd08912a44962a5fbd27d4244cdb6bf/research/gilbreath-nested-output-worst-prior-information-sharp-ratio.md), but require every split to have the same fractions p and 1−p, with 0<p<1. The order of splitting and the left/right placement may be adaptive. Let h=−p log p−(1−p) log(1−p); call the split lattice if −log p and −log(1−p) are integer multiples of a common maximal span d. Then the sharp best limsup of n times worst-prior information loss is
```
    L/(e h),                       nonlattice;
    L d/[e h (1−exp(−d))],          lattice.
```
Longest-gap insertion attains the limsup in both cases. In particular **every exact-midpoint schedule costs at least 2L/e**, and longest-midpoint insertion attains that price. Midpoints cannot match the varying-depth schedule's L/(e log 2) even if the splitting order is redesigned.

## Mandatory threshold tree defeats an adaptive reorder

Normalize total log span to one. For a threshold τ, there is a unique recursive stop rule on the binary split tree: split each node of length at least τ, then stop below τ. Its leaf count N_τ depends just on p and τ, not on which child is put on the left. Each leaf has length at least min(p,1−p)τ, for τ<1.

Consider any adaptive schedule of n splits/gaps with finite limsup of n times its loss; use n for its gap count. As in the [single-bin argument](https://github.com/eliottcassidy2000/math/blob/92a032d96dd08912a44962a5fbd27d4244cdb6bf/research/gilbreath-nested-output-worst-prior-information-sharp-ratio.md), its maximum gap is O(1/n). Take n=floor((1−ε)N_τ) as τ decreases along a sequence with τ N_τ bounded above and below by positive constants. The threshold tree has N_τ−1 mandatory splits, while the current schedule has performed just n−1. At least N_τ−n mandatory splits remain, possibly below other untouched nodes. All these missing splits sit below present leaves of length at least τ. Each such present leaf contains only O(1) threshold descendants because its length is O(1/n) and each descendant has length at least min(p,1−p)τ. Thus Ω_ε(n) present bins have length ≥τ. The [subcollection attack](https://github.com/eliottcassidy2000/math/blob/a930aa0fefd0b79c78aa4850de818f6f5414cff3/research/weil-gilbreath-deadline-all-interval-quantizers-minimax.md) makes their worst-prior loss at least Lτ/e−O(n^−2). It follows that the adaptive schedule costs at least (1−ε)L/e times the limiting τN_τ. Let ε decrease to zero. Conversely, longest-first with current maximum τ has n≤N_τ and its reconstruction upper bound gives J_n≤Lτ/e+O(τ²); hence it achieves this lower bound if τN_τ has the asserted limit (along the attainable threshold lattice when relevant).

## Counting the threshold leaves

In the nonlattice case the [size-biased renewal calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/a58000dba4352cdb76e1ba1fc50cfc28e0c6e817/abstract-concepts/gilbreath-deadline-nested-nonlattice-insertion.md) gives τN_τ→1/h. It is unaffected by including equality in the split rule, because the size-biased threshold atom is o(1).

In the lattice case write −log p=Ad and −log(1−p)=Bd with gcd(A,B)=1. Let S_j be the leaf count when the stopping rule is length **at most** exp(−jd). Then S_j=1 for j≤0 and S_j=S_(j−A)+S_(j−B) for j>0. The normalized v_j=e^(−jd)S_j satisfies v_j=p v_(j−A)+(1−p)v_(j−B). It converges by the finite irreducible aperiodic companion chain (backward-step lengths A and B have gcd one). Sum the recurrence from j=1 to K and take K→∞. The ending weighted sum is v_∞(pA+(1−p)B); the initial weighted sum equals
```
[p(exp(Ad)−1)+(1−p)(exp(Bd)−1)]/(exp(d)−1)
= 1/(exp(d)−1).
```
Thus v_∞=d/[h(exp(d)−1)]. To split lengths **at least** τ=exp(−jd), stop at length at most exp(−(j+1)d), so N_τ=S_(j+1). Consequently τN_τ→d/[h(1−exp(−d))], with the extra factor exp(d) exactly accounting for budgets just before the last of the tied gaps is split.

The distinction is an actual worst-prior information-loss result for nested interval quantizers in a synthetic channel, not a law for prime gaps.
