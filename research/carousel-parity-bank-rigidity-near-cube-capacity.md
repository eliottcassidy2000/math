# When a sharp carousel parity bank is forced to be even-weight

[Hadamard's bypassed-ring theorem](https://github.com/eliottcassidy2000/each-problem/blob/9ee932d8193636f64b2321a6938ab2a2664c9ad5/tournaments/carousel-bypassed-ring-sharp-one-error-degree-parity-budget.md) reduces optimal extra parity reads to n binary vertex labels of length r=1+ceil(log₂ n) with pairwise Hamming distance at least two. Even-weight labels are sufficient, but when are they **forced**, up to complementing read supports?

For r≥3 the largest set of binary r-bit labels with distance at least two that meets both parity classes has size **2^(r−1)−r+1**. Thus whenever n>2^(r−1)−r+1, every optimal carousel parity bank uses a single parity class (then a common translation makes it the even class). At n=32 all 32 even labels must be used, and after identifying row reordering and complementing individual read supports the number of optimal banks is **31!/6!**. At n=42, seven reads suffice and a mixed-parity bank is possible; the rigidity threshold for seven bits is n=59, so this observation distinguishes budget from rigidity.

## Geometric proof via the punctured cube

Identify each parity side of the r-cube with the (r−1)-cube by deleting the last coordinate. The neighbors on the opposite side of a set B are then exactly B and its external vertex boundary in the (r−1)-cube: the deleted-coordinate flip keeps the surviving coordinates, while every other flip changes one of them. If an independent set uses both sides, some opposite-side label survives outside B and its boundary. Removing that external boundary separates B from this survivor in the smaller cube. Since the d-cube is d-vertex-connected, the boundary has at least r−1 vertices. Therefore the number of labels from both sides combined is at most
```
|B| + 2^(r−1) − |B| − (r−1) = 2^(r−1)−r+1.
```
The bound is attained by a single label on one side and all labels outside its neighbors on the other. For completeness, d-vertex-connectivity follows by splitting into two (d−1)-cubes and inducting: after fewer than d removals, either each half has fewer than d−1 removals and a surviving cross edge joins the two connected halves, or all d−1 removals occur in one half and every remaining vertex there has its mate in the untouched half. The d=1 case starts the induction.

For 32, choosing labels is a bijection from the named vertices to the even half of the six-cube. Changing a parity read to the complementary vertex subset adds the same coordinate toggle to every label and changes the output by the known parity of the number of high-degree vertices. To compare two normalized even banks the common translation must itself be even. The action has group size 32·6!, including reordering the six extra reads. It is free: a common translation and coordinate permutation fixing every label must fix zero, hence have zero translation, and must fix each two-coordinate subset. Hence the number is 32!/(32·6!)=31!/6!. No permutation of the named survivor vertices is factored out.

More generally for n above the single-parity threshold the same free-action argument on a partial labeling holds, with orbit count (2^(r−1))_n/[2^(r−1)r!]. If a coordinate permutation plus translation fixed all n labels, its fixed set in the even affine space would be either the whole space or a proper affine subspace of size at most 2^(r−2); here n exceeds that half-size. A nonidentity coordinate permutation cannot fix the entire even space when r≥3.

This compares designs for the *bypassed* ring and one bad report total. It makes no claim about two-error repair or recovery of the hidden puncture, where four-label constraints can return.
