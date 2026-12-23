# Four-cycle conference switch: Moore-type half-block and a norm obstruction

Ordered session 087. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000087-pke-from-ro-needs-quantum-key/README.md); independent combinatorics.

Assume the degree-two conference trade of session 086 lies below t=3(n+1)/4. Its alternating four-cycles give t=4r and a matrix A of size m=2r with A²=nI, n=4k+1, diagonal ±1 and other entries 0/±2. Write F=(S'−S)/2. On the contrast basis F restricts to 2M, a signed matching involution. Change signs of basis vectors so all matched entries of M equal +1.

Then A'=A+4M and A'²=A² give AM+MA=−4I. Put K=A+2M. It satisfies KM+MK=0 and K²=(n−4)I. Every matched diagonal pair of A consists of opposite signs, and its matched off-diagonal entry is −2 (from the two diagonal equations). K therefore has zero matched off-diagonal.

## Integer half-block norm

Order each pair with diagonal +1 first. In the ±1 eigenspaces of M, K has the block form [0 Q; Qᵀ 0]. Although the basis uses sqrt(2), Q is an integer r×r matrix: if the ij pair-block of K is [a b; −b −a], the block coefficient is a−b or a+b according to the direction. Thus

* Q Qᵀ=(n−4)I;
* Q_ii=1;
* for i≠j, a,b∈{0,±2}. The unordered pair (|Q_ij|,|Q_ji|) is (0,0), (2,2), or (0,4) in either order.

The last assertion follows by using symmetry of K to transpose the ij block for ji.

Consequences:
1. If r is odd, n−4 must be an integer square, by the determinant.
2. If r≡2 mod4, no prime p≡3 mod4 can divide n−4 to valuation exactly one. Indeed the integral Smith exponents of Q pair by e_i+e_{r+1−i}=v_p(n−4)=1, because Qᵀ=(n−4)Q⁻¹. The reduction of Q modulo p has rank r/2; its row space is totally isotropic for the standard dot product. A full half-dimensional isotropic subspace implies that the determinant of the form is (−1)^{r/2} times a square: extend a basis of it and compute the determinant of the Gram matrix [0 B;Bᵀ D]. Here determinant 1 cannot have that form over F_p, because r/2 is odd and −1 is nonsquare. Contradiction.
3. Each row has a number s of entries of magnitude 2 satisfying s≡k−1 mod4, by the exact norm 1+4s+16w=4k−3. In the complement C of A's off-diagonal support, each matched pair has d=m−1−k missing neighbors, so s≤d and d−s is even. In particular, d≥ the least nonnegative residue of k−1 mod4.

## Moore-style two-layer complement

The support complement C is invariant under simultaneous swapping of all matched pairs, and has no matching edges. In the two shores it has adjacency [U V;V U], with U,V symmetric, zero diagonal, and row sums of U+V equal to d.

For two distinct vertices on the same shore which do not share a U edge, the earlier mod-2 equation yields (U²+V²)_ij=1 mod2. So each pair on one shore is adjacent or has an odd number of length-two witnesses, possibly through the opposite shore. Counting these witnesses recovers the degree-d Moore-like constraint d²≥r−1. This is a signed two-layer generalization of the degree-two odd-cycle to degree-three Petersen transition: a same-shore distance-two bound without a requirement that opposite-shore pairs be connected directly.

The extra determinant and local mod-4 constraints price a proposed extremal packing. They apply only to all-degree-two low-support trades; no existence conclusion for Moore-57 or unrestricted Erdős 151.

## Historical connections

Bott's parity split (integer norm after an involution eigenspace split), hidden tetrahedral pair register in Pythagorean ternary trees, and degree-three Petersen's two-step Moore census combine with Neményi's column-support inequality and the preceding four-cycle classification. The n−4 norm is an actual subtraction from the conference scalar, not a numerological echo.
