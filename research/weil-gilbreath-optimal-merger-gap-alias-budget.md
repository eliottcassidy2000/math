# How many positive half-gaps can merge the same integer edges?

Riemann's [midpoint-preimage reduction](https://github.com/eliottcassidy2000/math/blob/de16edda9dde9322c87898da4a5c3af325af3810/research/riemann-gilbreath-two-parent-integer-merger-earliest.md) says that if the later midpoint tests pass, the common half-gaps pulling two distinct integer right edges together are the preimages of one nonnegative midpoint m by the d folds in their common prefix. Retain only **positive** half-gaps. Write C=(c_0,...,c_(d−1)) for that prefix and F_c(x)=|x−c|.

## Sharp threshold for full doubling

For m≥1 and d≥1 there are at most 2^d positive preimages. Attaining 2^d requires a cap on the common-prefix entries of at least (m+1)2^(d−1), and this cap suffices. This is a bound on the common-prefix entries, not a cap on actual prime gaps. For distinct nonnegative integral values, an integral first midpoint is necessarily positive.

Run the folds backwards. The children of y are c+y and c−y, omitting the latter if negative; at y=0 the two coincide. Different y have disjoint child sets since F_c is a function. If there are 2^d positive leaves, every backward step must have two distinct children for each state, none zero (an intermediate zero forbids doubling at the following step, and a final zero is not counted). Thus at each reverse step the new c is at least M+1 for the preceding maximum M, and the resulting maximum is c+M≥2M+1. Starting at M=m, the last c is therefore at least (m+1)2^(d−1). Equality is achieved by choosing c=M+1 at each step. In forward order this gives C=((m+1)2^(d−1),...,(m+1)). Appending differing last coordinates (m−1) and (m+1) realizes this midpoint with no later tests; the renewed apex is 1 for all merging gaps.

These synthetic edges can be realized by positive integer half-gap tapes, not just formal rows: for any nonnegative right edge B with B[0]>0, choose the predecessor A[i]=B[i]+B[i+1] and use h=B[0]. The update returns B, and A[0]>0 when A is nonempty. Iterate to the empty edge. This does not make the tapes consecutive primes or require their old apices to be cold.

## Exact binary-prefix count

If all c_i are binary, remove zeros and let k be the number of ones. The map is then the k-th iterate of F_1. If m≥2 the only positive input is m+k: no orbit can leave {0,1} once it enters. If m∈{0,1}, the exact positive inputs are
```
1 ≤ h ≤ k+m,   h ≡ k+m (mod 2).
```
For h≤k, applying F_1 for h steps takes h to 0, then the remaining k−h steps alternate; h=k+1 also ends at 1. Larger h cannot end at 0 or 1. So the count is ceil((k+m)/2), linear in the number of pulses rather than exponential in the raw depth. E.g. 64 consecutive binary ones permit 33 positive merging inputs at midpoint 1. This identifies the precise difference between an inverse merge search in a cooled binary prefix and that in a tall synthetic prefix. A common suffix of later midpoint tests either retains or kills the whole candidate set.

Direct finite checks: all binary prefixes through length 10, m=0,...,5 (12,282 cases), and all sharp doubling examples for 1≤d≤10 and 1≤m≤8. The tests are independent of the above backward-set proof.

[Shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) here means one incoming gap has to pass every midpoint simultaneously; the first midpoint turns the rest into a deterministic suffix. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) tracks the reverse carry, and [exact versus partial traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes the multiplicity of compatible gaps from ambiguity in the merged apex. No unedited-prime guard follows from the synthetic examples.
