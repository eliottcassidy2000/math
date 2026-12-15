# A disjoint k-fork prices repeated reads exactly

The [three-state Smith-4/Smith-9 fork](https://github.com/eliottcassidy2000/math/blob/f84b515cd5a563b52da75d199bc9f53aaaa6ffae/research/gilbreath-smith-four-nine-repeatable-three-state-fork.md) generalizes to an arbitrary number of names. Consider a deterministic verdict on profiles, each name returning one symbol from any alphabet. A name may be read repeatedly; there are up to e wrong reports and s identifiable erasures in total. Suppose:

1. Some clean bank of k names determines the verdict.
2. There is a center A and k profiles B_i, each with verdict opposite A, whose nonempty disagreement sets S_i from A are pairwise disjoint.

Then the exact worst-case costs are **(k+1)e+k+s adaptive**, and **k(2e+s+1) fixed**. A verdict need not determine the whole profile. No complete Boolean cube or parity restriction is needed.

## Adaptive upper bound: only one name can remain uncertain

Get e+1 non-erased reports at each name in the clean bank. For name i, let b_i be the number of reports outside a chosen plurality symbol. Setting the true symbol to anything other than that plurality costs at least e+1−b_i wrong reports at name i, and at least Σ_(j≠i)b_j wrong reports at the other names, irrespective of their true symbols. Thus the plurality is already certain whenever b_i≤Σ_(j≠i)b_j. At most one index fails this inequality: two strict majorities of the total minority count are impossible. Read that name another e times without erasure to get a strict majority among 2e+1. All others are already certified. The paid total is k(e+1)+e+s. In particular a large alphabet does not require resolving all tied pluralities one by one.

## Matching lower bounds

For a fixed bank each S_i must receive 2e+s+1 queries counting multiplicity, since otherwise one can erase up to s disagreements and split the remainder into at most e wrong reports under each of A and B_i. Disjointness adds the costs. The clean bank with coordinatewise majority attains the lower bound.

Adaptively erase the first s reads, then answer according to A until k−1 different sets have received e+1 non-erased queries. Until that point any set still queried at most e times keeps its B_i possible under the center replies, so the strategy must continue. For the final set, let its first e reads agree with A and the next e with its B_i. Replies outside that set continue to agree with A. The adversary had given at most e replies to that set before committing to it, so the prescriptions are consistent. Up to the 2e-th read of the final set both verdicts remain possible. Thus at least (k−1)(e+1)+(2e+1)+s reads are necessary. For k=1 the same proof starts immediately with the final set; e=0 is also allowed.

For parity on a k-coordinate Boolean bank the center and its k single-coordinate flips give the obstruction with just k+1 profiles, compared with the entire 2^k cube. For k=2 this is precisely the three-state shadow of the four-vertex XOR chart: one of its four readings can be absent without lowering this error-correction price. A menu with overlapping disagreement sets need not satisfy the hypothesis or the conclusion. The model is deterministic adversarial corruption, not the independent stochastic noise model of [Feige, Raghavan, Peleg and Upfal](https://epubs.siam.org/doi/10.1137/S0097539791195877), and is not a claim about actual prime-gap frequencies.
