# Sharp threshold-versus-contact gap on dyadic Ferrers seams

The [24-piece contact atlas](https://github.com/eliottcassidy2000/math/blob/27240133a6600790e8d06e10fd77875122d0194b/research/mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md) models the strict moving seam as a shuffle. Put two marked breakpoints in slots 1≤a<b≤n. A contact query asks whether the number of marks in the first k slots is exactly j; an ordinary breakpoint comparison asks one coordinate threshold, a≤k or b≤k, up to complement. The distinction becomes exact beyond the original six-slot seam.

**Theorem.** For n=2^t and t≥3, thresholds require exactly 2t clean adaptive reads, whereas [contacts require 2t−1](https://github.com/eliottcassidy2000/math/blob/876bd74f70cd3240db557205ce4fed3a6617db53/research/mondrian-ferrers-seam-direct-four-query-tree-and-dyadic-family.md). For every n≥3, thresholds require exactly 2n−4 distinct fixed reads cleanly and cannot survive even one flagged erasure with no rereads.

## Adaptive lower bound

Write n=2h. By reflecting the slots and complementing the response if needed, the first nonconstant question can be taken as a≤k. If 2t−1 reads suffice, each first branch has at most 2t−2 reads left, and in particular at most h² possible states.

* **k≥h:** the yes branch contains both the h² cross-half pairs and the binom(h,2) pairs entirely in the first half.
* **h/2<k<h:** the yes branch contains the Cartesian product [1,k]×[k+1,2h]. A threshold touches just one factor, and an adversary keeps at least half that factor on each read. This requires ceil(log₂ k)+ceil(log₂(2h−k))=(t−1)+t reads in the branch.
* **k≤h/2:** the no branch contains every pair on at least 3h/2 slots. For h≥8, binom(3h/2,2)>h². At h=4 and k=1, the no branch has binom(7,2)=21>16. At h=4 and k=2, it is the six-slot problem. There the five nontrivial a-threshold yes counts are 5,9,12,14,15, and by reflection no possible first question splits into two branches of at most 8. Thus that branch needs at least five reads, not four.

Independent binary searches for a and b prove the upper bound. For four slots the threshold and contact optima instead coincide at three; ask a≤1 and either branch has three states readily searchable in two threshold reads. The six-slot optimum previously proved is five thresholds versus four contacts. An independent rectangular-state dynamic program confirms the threshold counts at every n from 3 to 40; the proof applies to all powers of two, not just the replay sizes.

## Fixed and flagged-erasure comparison

For each k=1,…,n−2, the pair (k,n) versus (k+1,n) differs at exactly the one comparison a≤k. For each k=2,…,n−1 the pair (1,k) versus (1,k+1) differs only at b≤k. These disjoint banks force all 2n−4 comparisons, which suffice to find the coordinates. A single erasure of the sole distinguishing physical comparison makes either neighboring pair indistinguishable, even with feedback: equal preceding answers give the same transcript and the same query sequence. Each genuine comparison refers to one marked/unmarked breakpoint pairing, not two copies in logically complementary wording.

The full contact bank can instead tolerate a flagged erasure, since moving between two states changes two physical contacts at some rank. These are observer bounds on strict paths, not geometry or a claim about new equal-area integer tilings. The exact-one contact gains a bit by testing a state jointly, not by learning either length.
