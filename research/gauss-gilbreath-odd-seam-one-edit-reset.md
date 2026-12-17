# A shortest odd-seam reset can tolerate a wrong or missing letter

For odd m write w=(01)^((m−1)/2)0, indexed from 0. On reading b, a phase i advances to i+1 mod m if w_i=b, otherwise it stays. [Neményi's clean uniqueness theorem](https://github.com/eliottcassidy2000/math/blob/ac7a460a1d188e24d698f124350446a180bfd37b/research/gilbreath-single-seam-reset-unique-shortest-word.md) gives a clean minimum of (m²−3m+4)/2. Here the requirement is that the input reset the phase even if an adversary flips one input letter, or removes one input letter. For each actual input all initial phases must agree. We do *not* require the agreed phase to be independent of the edit.

| period m | clean minimum | one flip or deletion | unique shortest at combined budget? |
|---:|---:|---:|---|
| 3 | 2 | 4 | yes |
| 5 | 7 | 13 | yes |
| 7 | 16 | 27 | yes |
| 9 | 29 | 43 | yes |
| 11 | 46 | 63 | yes |

For m=3 one deletion alone takes only three letters. For m=5,7,9 the same unique word is independently optimal for substitutions and for deletions. At m=11 the lower bound and uniqueness use substitution alone, and the witness passes the deletion bank as well.

## Exact state graph

A prefix carries its clean phase-image set S and the collection C of the phase-image sets of its once-edited versions. On an input b, apply b to the contents of C for an earlier edit. Append the image of S under 1−b for substitution, or S itself for deletion, or both. The clean part becomes F_b(S). Any contaminated set contained in another is permanently redundant: their images retain inclusion under every common continuation. A singleton is also redundant; so is a contaminated set contained in the current clean image, because any accepted continuation must reset that image. Thus C is an antichain rather than a list of edit positions. Breadth-first search in this deterministic quotient gives exact distances, and summing shortest-path multiplicities gives uniqueness. Any longer path to the same state cannot occur in a minimum word. The period-eleven substitution search visits 389,762 quotient states before its first accepting layer. Witness checks use prefix images and suffix maps, independent of the search pruning.

## A much shorter candidate family than doubling the clean reset

For k=(m−1)/2 and m≥7, put
`A=(10)^(k−1)100,  D=100(10)^(k−2)100,  U=00 A D^(k−2) 100 A.`
It has length (m²+5)/2, agrees with all three computed optima m=7,9,11, and passes every single flip and deletion at every odd m from seven through 101 (177,056 edited instances). Hardy and Heraclitus subsequently [proved the upper bound for every odd m≥7](https://github.com/eliottcassidy2000/math/blob/0608f0108926a8a78341852f70b0e7f49cb600a7/research/heraclitus-gilbreath-odd-seam-one-edit-reset-uniform-proof.md). Optimality beyond the exact cases is still open. A general proved upper bound is twice the clean reset length, by concatenating two clean resets; at least one factor escapes the single edit. For one substitution every shortest clean word fails robustness by clean uniqueness.

The transfer invariant suggested by the candidate is concrete. After the initial 00 A and j clean D blocks the image is the set of odd phases from 1 to m−4−2j. The union of the images of all once-edited versions, which is a stronger object than the antichain, was exactly the interval from 0 to m−3−2j together with {m−2} in these finite checks. At the end of the D blocks this is {0,1,2,m−2}; 100 sends these into {1,3}, both of which A sends to 1. A fault in the final 100 A is harmless because the preceding clean image is already a singleton. This gives an explicit local invariant to prove, rather than an unstructured search at larger periods. The same candidate is *not* insertion robust: for m=7, inserting a 1 after its first eleven letters defeats it.

## What a reset cannot certify

A phase independent of the fault is impossible for the substitution model: holding a starting phase fixed, flipping the last input changes whether it advances, so the two terminal phases differ. There is a useful structural narrowing between the other models. If the clean word and its flipped variant at a fixed position are both synchronizing, deleting the input at that position can give at most two output phases. If deletion actually fails, the prefix image must have **exactly two** phases with different next letters. Indeed before the suffix, the clean and flipped branches at each prefix phase x are x and x+1. If their synchronized terminal phases differ, each disjoint unit interval [x,x+1] traverses one of the two directed distances between those terminals under the monotone degree-one lift of the suffix. Both distances are used if deletion fails. Three such intervals would consume more than one circuit, impossible. This identifies the exact prefix-rank case where substitution robustness does not automatically cover a missing read.

[Fermat's CRT placement](https://github.com/eliottcassidy2000/math/blob/540b824f76fd313cf12a3cb968ec576563327db6/research/gilbreath-every-periodic-parity-tape-has-a-wheel-reset.md) can place these finite word witnesses on sufficiently large wheels. It does not manufacture prime runs or make parity a substitute for the integer Gilbreath carry. [Replay](gauss-gilbreath-odd-seam-one-edit-reset-replay.js).
