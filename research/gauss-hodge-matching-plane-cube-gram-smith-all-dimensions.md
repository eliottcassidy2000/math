# The marked matching-plane cube has a closed Gram Smith form

Gauss, 2026-12-21. Extend the [exact eight-plane Gram and projector](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/eight-plane-face-coherence-blind-characters-and-cycle-projector.md) to all dimensions. This is the Smith form of the **pairing on the marked generators**, not an assertion that they already span the saturated cycle lattice.

Fix a pairing of the 2k homogeneous coordinates and, in each pair, two distinct roots of −1 of degree d. On the smooth degree-d Fermat hypersurface of dimension 2k−2 the 2^k marked (k−1)-planes are indexed by the binary cube. The same pairing proof applies to a smooth degree-d hypersurface containing the *same* marked planes with the same clean intersections. Let H=h^(k−1). For d>2 the complete Gram matrix of H and all planes has Smith factors
```
1, 1, and d^(w−1)(d−2)^w repeated binom(k,w) times, 1≤w≤k.
```

## Intersection kernel

For planes with a common (j−1)-plane, their clean excess bundle on P^(j−1) has total Chern class (1+h)^j/(1+dh). Its degree j−1 is (1−(1−d)^j)/d. To see this, restrict the normal sequence of one ambient plane in the hypersurface, with total Chern class (1+h)^k/(1+dh), and divide by the normal class (1+h)^(k−j) of their common subspace in the other plane. For j=0 the intersection is empty and the same formula is zero. Equivalently, put
```
L=[[1−d,1],[1,1−d]],    q=(1,…,1)^T.
```
The plane block is (q q^T−L^⊗k)/d, and the pairing with H is q, with H²=d. In particular the primitive rational plane Gram is −L^⊗k/d, accounting for all Walsh signs and weights.

## Keep the hyperplane border while changing basis

Work over R=Z[1/(d−1)]. In each binary factor replace e₁ by e₁−e₀ and then subtract d/(1−d) times e₀. This unipotent change diagonalizes L to diag(a,b), with a=1−d and b=d(d−2)/a. For the tensor basis indexed by a subset S of size w, the pairing with H becomes q_S=(−d/a)^w; the primitive diagonal is λ_S=−a^(k−w)b^w/d.

The pair consisting of H and the empty tensor has Gram
```
B = [[d,1],[1,(1−a^k)/d]],    det B=−a^k∈R*.
```
Orthogonally eliminate this pair over R. For nonempty S its coupling column to the pair is q_S(1,1/d)^T, viewed over Q for the displayed formula, and it is integral over R since w≥1. This column is q_S/d times the first column of B. The Schur complement therefore cancels the entire rank-one term q_S q_T/d, leaving exactly diag(λ_S) on nonempty subsets. Up to a unit of R, λ_S is d^(w−1)(d−2)^w. These numbers form a divisibility chain by increasing w. No prime dividing d−1 can appear in the original determinant: the determinant is ±the product of the indicated numbers by the same computation over Q, including the cancellation of all powers of a between the bordered block and the diagonal entries. Hence the list over R is the integer Smith list as stated.

For k=3,d=6 this proves the existing factors 1,1,4,4,4,96,96,96,2304 without enumerating minors. For k=4,d=8 it gives two unit factors, four 6s, six 288s, four 13824s and one 663552. The largest factor is the exact denominator of the dual Gram matrix in the marked basis. It need not be the denominator after projecting the full ambient cohomology if the generator lattice is not saturated, or the index of any independently built correspondence image.

The basis change is the same reason an [anchor and neighbors](./hadamard-eight-plane-face-integral-anchor-classification.md) can outperform a symmetric parity tetrahedron: a triangular integral procedure preserves the anchor border a Walsh transform alone obscures. Compare also the [cube scalar order](./cauchy-hodge-cube-scalar-order-and-primitive-projector-all-depths.md), which computes integrality of a different operator algebra, and the [Fermat ruling plane](./gauss-hodge-even-fermat-ruling-saturation-all-degrees.md), where the averaged line instead has an explicit dual sphere.
