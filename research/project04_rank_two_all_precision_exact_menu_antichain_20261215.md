# Rank-two degree banks at every precision: the cylinder antichain gives the exact menu

**Local DVR theorem.** Work in the [Project 04 coefficient-read setting](https://github.com/eliottcassidy2000/math/blob/0c2d57832aefdadeabe5cb0a4872fb078615b958/research/project04-smith-degree-banks.md), with two input coordinates and full coefficient matrix of rank two modulo the uniformizer π. A numerical menu is a multiset of primitive projective covectors over the DVR. At each precision one may select a different pair from it, but that pair must realize the entire optimal degree profile at that precision. This is a module-generator problem on the stated comparison algebra, not a claim about the original Lean implementation.

For each degree cutoff s, let v₁≤v₂ be the Smith exponents of the coefficient tail above s (∞ for a missing exponent). If v₁<v₂, associate one requirement to this tail:

- If v₂ is finite, normalize a Smith basis and use the primitive projective cylinder cut out by the first normal modulo π^(v₂−v₁).
- If v₂=∞ and v₁ is finite, use the single projective point that is the exact kernel of the rank-one tail.

Discard duplicate requirements and every requirement that contains a smaller one. The remaining sets are pairwise disjoint. Let h be their number. The exact clean menu size is **h** if the remaining requirements occupy at least two residue directions, **h+1** if they occupy exactly one, and **2** if there is no requirement. One need not make or search a choice separately for every precision.

## Why deepest cylinders suffice

For a fixed cutoff and precision k, the important case is v₁<k≤v₂: exactly one low-degree generator is needed. In Smith coordinates the primitive vectors producing it satisfy the single first-coordinate congruence modulo π^(k−v₁), because the other invariant factor vanishes at precision k. These are exactly the points reducing to a given point of the projective line at that digit depth. If k≤v₁ the tail is zero and every equation is already below the cutoff; if k>v₂ there is no primitive low-degree generator at that cutoff. Thus a fixed tail gives nested cylinders. When v₂ is finite the smallest is at k=v₂. When v₂=∞ the intersection is its exact primitive kernel point, which exists over the DVR without any completeness assumption. A finite menu meeting every level must meet that intersection: if each of its points differs from the kernel, choose a precision exceeding each point's finite agreement length.

At a fixed precision, the one-dimensional low-generator constraints from the different cutoffs are nested as well, directly by row deletion. A read in the tightest constraint and any read with independent residue are an optimal pair for that entire degree flag. When no one-dimensional constraint is present, any two independent residues work.

Distinct projective cylinders and singleton points are either nested or disjoint: reducing two potential centers to the shallower depth witnesses the alternative. Therefore a menu must allocate one read to each minimal set. If all these reads have one residue direction, any optimal pair still needs another direction. Conversely picking one point per minimal set, and adding a second direction only when needed, realizes every optimal pair. This is the [residue-tree distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) in an integral coefficient register. In particular it applies to the [unbounded single-direction example](https://github.com/eliottcassidy2000/math/blob/50a1002da2e99d7559698bdec9317bf15de5b643/research/project04-rank-two-fixed-bank-unbounded-at-one-residue-line.md) without restricting to its selected tests.

## Sharp degree bound, including the all-precision endpoint

At polynomial degree L there are at most L nontrivial tails, so no more than L+1 reads are needed for a full-rank-two univariate register. This is sharp already over the split algebra R×R and over any fixed residue field. Set
```
B(a,b) = a + Σ_(j=1)^L π^v_j (b−π^j a) X^j,
v₁=0,   v_(j+1)=v_j+j+1.
```
The first two rows are independent mod π. At cutoff j−1 and k=v_j+j+1, later terms vanish. The required primitive read is b/a≡π^j mod π^(j+1), with a a unit. The L cylinders are disjoint but all have residue direction (1:0), so any menu needs L+1 entries. This forces a *full all-precision* upper and lower match, not just a lower bound on the chosen test list.

## Erasing stored entries

Allow repetitions and require the menu to work after any E stored entries are erased, with the surviving bank visible to the reader. If h>0, multiply the clean formula by E+1. Each minimal set must retain an entry, so before deletion it needs E+1 copies; if they occupy one residue direction, E+1 additional entries are needed outside that direction. Repeating the attaining clean menu suffices. If h=0 and the residue field has q elements, the exact size is ceil((q+1)(E+1)/q). A bank of size n must satisfy n−m≥E+1 for its largest residue load m, and balancing the q+1 directions minimizes m to ceil(n/(q+1)). This is an erasure theorem with repeatable entries. It does not promise a fresh projective replacement for an erased singleton kernel point, and does not identify a section across different primes.

## Fresh erasures and computing the tree without choosing Smith bases

At any bounded precision horizon, every nonempty requirement is a positive-radius projective cylinder, with infinitely many distinct projective lifts in the DVR. Consequently the same erasure prices hold with distinct stored covectors: replace the repeats in each cylinder by distinct points in that cylinder. Across **all** precisions of a nonconstant univariate rank-two register, in contrast, there is always an exact kernel point from the lone leading row. Distinct projective covectors cannot protect that point against even one erasure. Indeed all rank-one tails that persist at unbounded precision share this same kernel, by tail inclusion and the common nonzero leading row. The obstruction is therefore one unavoidable exact point, not an unbounded number of required exact points.

To extract a finite cylinder, take any tail row containing an entry of valuation v₁ and divide it by π^v₁. At the relevant depth its primitive equation is the normal: eliminating its unit pivot leaves the residual column with minimum valuation v₂−v₁ in the normalized tail. Equivalently v₂ comes from the least valuation of a nonzero two-row minor minus v₁, or is infinite when no such minor exists. Thus valuations and one named pivot row per tail suffice to build the inclusion tree. This avoids tracking a noncanonical change-of-basis matrix across precisions.
