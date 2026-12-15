# Quaternion product defects: Schur bits cancel in pairs

The [dicyclic case](https://github.com/eliottcassidy2000/math/blob/9894d46613a1c09b9a0bb896b7bd1672aee514f1/research/scalar-dicyclic-even-parameter-exact-schur-bits.md) distinguishes scalar Frobenius depth from rational representation descent. Cartesian products give a third operation: two quaternionic blocks can **cancel** their Schur obstruction even when both factors individually require doubling.

Let (G=Q_8^k), k≥1. Write M for the maximal scalar integral Frobenius order, L for the rational-valued virtual complex character lattice, and R for characters of virtual representations defined over Q. Then
$$
\begin{aligned}
\log_2[M:L]&=6k5^{k-1}-5^k-2^k+2,\\
L/R&\cong(\mathbb Z/2)^{(5^k-3^k)/2},\\
\exp(M/R)&=\exp(M/L)=2^{3k-2}.
\end{aligned}
$$
In particular for (Q_8^2), the scalar defect index is 2³³; eight independent Schur conditions raise the full index to 2⁴¹, while the largest order of an element of either quotient is 16. This does not identify the full Smith type or assert that the extension of the two quotients splits.

## The scalar depth determinant

All characters of Q₈, and hence all tensor product characters, are rational-valued. Inversion is conjugation on every individual factor class, so the ordinary and rational conjugacy classes of (Q_8^k) agree. The class sizes in one factor are 1,1,2,2,2. By the [weighted orthogonality index formula](https://github.com/eliottcassidy2000/math/blob/4c5c14c5cfb21c643852bac0f48f637f59fae3f9/research/scalar-rational-character-defect-determinant-all-finite-groups.md), the lattice L has index (2^{6k5^{k-1}}) in the full mark lattice: the group size is (2^{3k}), there are (5^k) marks, and the product of their class sizes is (2^{3k5^{k-1}}).

There are (2^k-1) nonidentity central marks, each order two and with an incoming square root (choose a noncentral class at each −1 coordinate). The (5^k-2^k) other marks have order four. The incoming-depth congruences therefore require 4 on every central nonidentity edge and 2 on every other edge. The full mark index of M is (2^{5^k+2^k-2}). Dividing these two indices gives the first formula.

## Parity of the number of quaternion factors

The rational group algebra splits as `Q[Q₈] = Q^4 × H`, with H the Hamilton quaternion algebra over Q. The +1 central idempotent part is the group algebra of (C_2^2); in the −1 part the two generators anticommute and each squares to −1. H is division over Q because its norm is a sum of four squares and is zero only at zero. Quaternion conjugation identifies H with its opposite algebra, and
`H ⊗ H ≅ End_Q(H) ≅ M₄(Q)`
via left multiplication and right multiplication by the conjugate. Thus a tensor block with an even number of quaternion factors is split, and one with an odd number has the same division algebra H. In character terms the corresponding complex tensor has rational Schur index 1 or 2 respectively. The number of odd selections, with four linear choices at each position not selected, is `((4+1)^k−(4−1)^k)/2`. These are independent multiplicity congruences, proving the second formula.

## The added Schur conditions do not increase the exponent

The maximal scalar order has the constant basis vector and the incoming-edge basis vectors: 2 times the indicator of an order-four class, or 4 times the indicator of the subtree at a nonidentity order-two mark. When paired with an irreducible complex character, both types have numerator divisible by 4 before division by `|G|=2^(3k)`. For a leaf this uses its class size at least 2; for the other type it uses the explicit weight 4. A leaf with exactly one noncentral coordinate attains numerator 4 on pairing with the trivial row. This already gives exponent (2^{3k-2}) for M/L.

On each odd-quaternion tensor row all values are even (the two-dimensional quaternion character is 0 or ±2 in one factor). The same basis vectors have numerators divisible by 8 on these rows. This extra factor precisely pays the additional requirement of an even complex multiplicity for membership in R. The constant vector is already an actual rational character. Thus the same power (2^{3k-2}) sends M into R; the trivial-row leaf still proves sharpness. The parity cancellation here is tensorial representation descent, not a cancellation of a required integral Frobenius digit or a claim about a global geometric shtuka.
