# A single feedback vertex misses at least 1−log 2 of the odd path counts

Consider all tournaments that can be made transitive by deleting **one vertex**, with no restriction on how many arcs incident to that vertex disagree with an ordering. Let D(X) be the number of distinct Hamilton-path counts at most X in this class. Then
```
D(X) ≤ (log 2) X/2 + O(√X).
```
Thus, even allowing arbitrarily many reversals at a single endpoint, at least 30.68% of the odd targets are missed in lower density. This is an upper bound for *distinct* counts, not an equality or an assertion that the missing values are missed by other tournament families.

## The count bank and its involution

By [Shannon's common-tail formula](https://github.com/eliottcassidy2000/math/blob/880ea4c440ba5a35d87fa7c505ebe9799a03a968/research/chan-pak-two-back-edges-shared-endpoint-exact-seven-lane.md#any-number-of-reversals-at-a-common-tail-a-two-sided-limiting-shape), place the distinguished vertex c last and read the n-vertex transitive base in increasing order. The orientation is a binary word s; it suffices to keep words with first bit 1 and last bit 0. Indeed leading zeros and trailing ones are singleton strong components and can be removed, leaving the count unchanged. If no such core remains the tournament is transitive and H=1. For a core, the formula is
```
H=1+Σ_(i<j) s_i(1−s_j)[2^(j−i−1)+1_(j=i+1)].
```
It gives 1+2^(n−2)≤H≤2^n for n≥2: use just the first-last pair for the lower bound, and for each fixed zero at j the preceding geometric sum plus adjacency is at most 2^(j−1) for the upper bound. Complementing and reversing the word is an involution that preserves this exact weighted sum. Hence one needs at most one candidate count per orbit. For a fixed n and cutoff X, the orbit count is half the number of words below the cutoff, up to O(2^(n/2)), since an involution-fixed word is determined by its first half.

## Capacity at every logarithmic phase

By the [uniform two-sided coupling](https://github.com/eliottcassidy2000/math/blob/880ea4c440ba5a35d87fa7c505ebe9799a03a968/research/chan-pak-two-back-edges-shared-endpoint-exact-seven-lane.md#any-number-of-reversals-at-a-common-tail-a-two-sided-limiting-shape), H/2^n differs from a product of two independent Uniform[1/2,1] variables by O(2^(−n/2)+n 2^(−n)), uniformly in the coupling. The limiting density is bounded, so letting F be its distribution function, the number of candidate orbits below X is
```
2^(n−3) F(X/2^n) + O(2^(n/2)).
```
Write X=2^m y with 1≤y<2. All lengths n≤m contribute their whole banks, and n≥m+3 contribute none. Thus, treating matches between lengths as if distinct, the candidate-orbit capacity (and therefore an upper bound on distinct counts) is
```
2^(m−2) [1 + F(y/2) + 2F(y/4)] + O(√X).
```
The phase cancels exactly. The respective two pieces of F are
```
F(x)=1−4x+4x log(4x)         for 1/4≤x≤1/2,
F(x)=−3+4x−4x log x          for 1/2≤x≤1.
```
Substitution gives 1+F(y/2)+2F(y/4)=2y log 2. Hence the orbit capacity is (log 2)X/2+O(√X) with no base-two oscillation. Actual coincidences within one length or across lengths can only lower it. The argument is about density among odd integers; an upper bound of order X alone cannot give a density bound within the primes.
