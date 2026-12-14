# A strict left run has a sharp simplex height cost

This quantifies the finite/infinite gap in the [sliding mask classification](https://github.com/eliottcassidy2000/math/blob/2df55e445d91794e48dfb57dadee4e50d4b86166/research/hadamard_gilbreath_sliding_masks_finite_and_infinite_classification_20261214.md). Let a positive integral row have w entries and require the next k entire comparison rows (1<=k<=w-1) to win left. Its first entry is at least
```
  binom(w-1,0)+binom(w-1,1)+...+binom(w-1,k),
```
and this is attained with a unique initial row at equality.

Proof: the kth difference row consists of positive integers, so is componentwise at least the all-ones row. Moving upward from a given child row, the parent is uniquely determined by its final entry; its smallest possible positive parent is the array of backward partial sums of the child plus one. Both operations preserve coordinatewise order. Repeating from layer k yields the lower bound and equality array a_j=sum_{i=0}^k binom(w-1-j,i) for j=0,...,w-1, by Pascal's identity. Every boundary or bottom-row increase affects the first entry, giving uniqueness. If the starting row may end at zero rather than one, remove just the binom(w-1,0) term; the strictly-left requirement keeps all child rows positive.

In a tournament-inspired comparison triangle, a homogeneous stack of k left layers is therefore not merely a sign pattern: it carries a visible truncated Pascal height budget. If it follows r prior layers of strict comparisons in a Gilbreath patch with w+r input gaps, its first height is bounded above by the maximum of its first r+1 source gaps by the local max rule. Thus that named cone must already have a half-gap at least the displayed bound. In particular an all-left patch on m prime labels requires its first half-gap to be at least 2^(m-2), and the mirror all-right patch requires a last half-gap that large. This does not assert that consecutive primes attain any of the integer extremizers.
