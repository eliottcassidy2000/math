# 001: Exact three-way threshold-set intersection versus pairwise receipts

Scope assessment: [000001-threshold-ml-dsa](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000001-threshold-ml-dsa) is an extensive signature engineering/formalization directory. We inspected the directory manifest, not its implementation, attack descriptions, parameters, or security proofs. The independent session is a pure extremal set theorem prompted by the abstract notion of a threshold, with no connection claimed to the cryptographic construction.

Let A,B,C be three subsets of an n-element universe, each of size k. Suppose their three pairwise intersections each have size b, and let t be the size of their shared triple intersection. The exact possible integer interval is

max(0,2b-k) <= t <= min(b,n-3k+3b).

Necessity and sufficiency: the seven inside Venn region sizes are t, three copies of b-t, and three copies of k-2b+t, with union size 3k-3b+t. These and the outside region n-3k+3b-t must all be nonnegative. Conversely choose disjoint regions of exactly these sizes. All integers in the interval attain the same pairwise data.

At n=6,k=3,b=1 there is no triple witness (t=0 or1, actually upper min(1,0)=0, so only 0); the union fills the universe. At n=7,k=3,b=1 both t=0 and t=1 occur. The same (k,b) receipts gain an extra global option on adding one unused site. At n=5,k=3,b=2 the forced interval is 1<=t<=2: the common witness cannot vanish.

## Exact number of named configurations

For each admissible t the number of ordered triples of subsets is the multinomial
n! / [t! ((b-t)!)^3 ((k-2b+t)!)^3 (n-3k+3b-t)!].
Thus a uniform triple conditional on all pairwise counts has a finite distribution proportional to these weights. The ratio of weights at t+1 and t is
(b-t)^3 (n-3k+3b-t) / [(t+1)(k-2b+t+1)^3].
This decreases throughout the admissible interval, so the conditional shared-size distribution is log-concave and unimodal, with at most two adjacent modes. The integer feasibility threshold, modes, and exact mass are all visible from the Venn receipt; a pairwise Gram matrix supplies none of those higher labels by itself.

For any number r of k-subsets, without pair constraints, the sharp universal common-intersection bound is max(0,rk-(r-1)n) by taking complements and making their union as large as possible. Even perfect pairwise agreement about sizes should not be substituted for that global witness unless the exact Venn constraints justify it. This is ordinary set theory and finite counting.

Three roots: [Petersen endpoint short affine relations](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-endpoint-short-affine-relations-two-three.md), [exterior contact moments and matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exterior-page-contact-moments-and-matching.md), [cross-prime component forest](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/weil-poveda-cross-prime-support-decoder-np-completeness.md). The previous session's gateway reminds us that the title supplied only an abstract threshold cue; it does not justify any conclusion about this signature scheme.
