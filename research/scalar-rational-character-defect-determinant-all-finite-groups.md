# Exact scalar character index for all finite groups

Extend the [abelian index and defect-exponent formula](https://github.com/eliottcassidy2000/math/blob/a9c805921f7b5f03e266581982d9bb606722a55e/research/scalar-abelian-character-defect-exact-index-and-exponent.md) and the [cyclic fixed-point-free semidirect examples](https://github.com/eliottcassidy2000/math/blob/ced1bfc130c5fb2f6a698533dc2ca2e7e0406da0/research/scalar-frobenius-saturation-cyclic-frobenius-groups.md). For a finite group G let N be the number of rational conjugacy classes of elements, indexed by conjugacy classes of cyclic subgroups C. Let o_D be the lengths of the Galois orbits D on complex irreducible characters. Let L be the lattice of rational-valued virtual **complex** characters, and M the maximal integral scalar order for the prime power maps on these rational marks.

The two absolute indices in the full coordinate lattice are
$$
[\mathbb Z^N:L]^2
=|G|^N\frac{\prod_D o_D}{\prod_{[C]} [G:N_G(C)]\varphi(|C|)},
\qquad
[\mathbb Z^N:M]=\prod_p p^{\sum_{[C]:p\mid |C|}(h_p([C])+1)} .
$$
Here (h_p([C])) is the maximum incoming length of a strict p-power chain at the child C. The exact gap is the ratio of the positive square root of the first formula and the second formula. In particular this computes the scalar index from ordinary character and cyclic-subgroup information, without inferring it from exponent alone.

The first formula is weighted character orthogonality. Basis rows are Galois sums of distinct irreducibles, so squared norms are o_D. A rational element class has exactly ([G:N_G(C)]\varphi(|C|)) elements: this counts conjugate cyclic subgroups, then distinct generators of each. Use these weights in the inner product matrix and take the determinant. If one instead asks for characters realizable by representations **over Q**, not all rational-valued virtual complex characters, each Galois orbit row must additionally be multiplied by its rational Schur index. This multiplies the index by the product of those indices and is a distinct realization question.

For the second formula, a prime p fixes all cyclic subgroup marks of order prime to p. Every other mark has a unique parent by taking p-th powers and strictly decreasing order, so after removing the loops the edges form a rooted forest, even for nonabelian G. Each active edge has required difference modulus (p^{h_p+1}) by the [incoming-depth theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md). The edge differences and root values are unimodular integral coordinates for that forest. Since different primes impose conditions of relatively prime index, their indices multiply by CRT. The lattice L is contained in M because Adams operations on complex virtual characters preserve the rational invariant lattice and reduce to Frobenius, and its coordinate values are integers.

## A first simple-group example

For A₅ the rational classes have sizes **1,15,20,24**, with the two ordinary 5-cycle classes merged. The [GAP/ATLAS table](https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/ctbltoc/data/A5.html) gives irreducible orbit sizes 1,1,1,2 (the two degree-three irreducibles pair). This yields determinant index 60 in the full coordinate lattice. The nontrivial power edges lead from prime orders 2,3,5 directly to the identity, so the maximal order has index 30. The character defect therefore has **index two**. The identity-supported function of value 30 is a witness, since its pairing with the trivial row is 1/2.

This is a scalar integral comparison, not a characterization of projective gluing or a proof of a global height statement.
