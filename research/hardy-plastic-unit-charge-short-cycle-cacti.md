# A cubic field exactly suffices for cacti with cycles of length 3–5

The [totally real obstruction](https://github.com/eliottcassidy2000/math/blob/5b000560f6ebf5c960d96d058b4d96b94ea32a05/research/integral-bond-charges-total-positivity-tree-obstruction.md) shows that a cycle prevents all rooted bond sums from being totally positive units over a totally real number field. Under the alternative requirement of positivity at **all real embeddings of a field with at least one real embedding, allowing complex places**, every connected cactus with cycles of lengths at most five admits such charges. If it has a cycle, the least field degree is exactly three.

Take a root alpha of alpha^3=alpha+1 at the unique real embedding; alpha>1. The monic cubic t^3−t−1 has no rational root and discriminant −23, so this is an algebraic integer in a cubic field with exactly one real place. Consider the five increasing marks
```
0, 1, alpha, alpha², alpha³.
```
All their positive pairwise differences are units. Those from zero are powers of alpha, and alpha itself is a unit. Of the other differences, alpha−1 is a unit since the polynomial has value −1 at 1 (or use (alpha−1)alpha(1+alpha)=1); alpha²−1=alpha^(-1), alpha³−1=alpha, alpha²−alpha=alpha(alpha−1), alpha³−alpha=1, and alpha³−alpha²=alpha²(alpha−1).

**Cycle construction.** Root the cycle at an arbitrary chosen vertex. Assign the successive differences of the first k marks, in cyclic order along the other k−1 vertices, for k=3,4,5. At the root assign the negative sum. A root-free bond shore on a cycle is a contiguous arc not containing the root. Its charge is the difference of two of the marks, hence is a positive unit. An edge block gets +1 away from its root and −1 toward it.

**Gluing.** Root the entire cactus at a global vertex. Each block gets the local root closest to that vertex and contributes its own balanced charges at the shared vertices. Every bond of a connected graph lies inside a single block: any two distinct edges in it lie together on a cycle, formed by joining their endpoints inside the two connected shores. Thus for a cactus, all other blocks lie entirely on one side of that bond and have zero total; the active block has exactly the root-free shore prescribed by its local root. This proves positivity and the unit condition simultaneously. A real embedding of degree one or two forces a totally real field, which is impossible in the presence of a cycle by the cited obstruction. If it is a tree, degree one suffices.

This is a finite unit-charge certificate, not shtuka/Frobenius descent. The field discriminant −23 offers a separate numerical echo of the 23-point Golay construction, not a connection between their mechanisms.
