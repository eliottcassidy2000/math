# The marked-depth versus unmarked cover gap holds in every symplectic rank

Extend the [rank-two depth calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796972054849479) and the [finite Lagrangian gluing test](gauss_absolute_polarized_lagrangian_state_cover_20261211.md). Let L₀ be standard symplectic rank 2r over Z_p. Scale the form by p^k and use the order Z_p·I+p^k End(L₀), with full Sp(L₀) transport. For the outer rectangular depth type (relative exponents −k r times and 0 r times), the minimal marked cover degree is
 p^((k−1)r(r+1)/2) ∏_(i=1)^r (p^i+1).
If depth is unmarked, the minimal degree is **one for even k** and **∏_(i=1)^r (p^i+1) for odd k**, in every rank. In particular arbitrarily thick comparison can retain no extra cost when one is allowed to change the integral depth. This is a finite symplectic toy model, not a construction or a height estimate for absolute shtukas.

## Outer depth and its regular refinement

The marked lattices are exactly L=L₀+p^(−k) Ũ with U a free Lagrangian direct summand over Z/p^k, and Ũ its full inverse image in L₀. The outer type is exactly what makes the quotient a free rank-r summand. For the scaled pairing, lattice self-duality is the perfect orthogonal-complement condition U=U^⊥ modulo p^k. Stability under the order is automatic since L is between L₀ and p^(−k)L₀. The symplectic group acts transitively on these states by choosing a symplectic basis adapted to U. The usual finite-field count is ∏(p^i+1): count pairs of a nonzero vector and a Lagrangian containing it, then recurse on its symplectic orthogonal quotient. In lifting one modulus digit, after putting the old state in coordinate position, any lift is a graph of a symmetric r×r matrix in the new digit. Thus its lift count is p^(r(r+1)/2) at each step, including p=2.

The kernel acting on the entire marked orbit consists exactly of scalar units u with u²=1. Fixing the two coordinate Lagrangians makes the matrix block diagonal, of the form (A,(A^−1)^T). Fixing every symmetric graph means A^T S A=S for every symmetric S. Taking S=E_ii shows A_ii²=1 and A_ii A_ij=0 for j≠i; hence A is diagonal even in the presence of nilpotents. Taking S=E_ij+E_ji forces all diagonal entries equal. The least regular cover is therefore |Sp_(2r)(Z/p^k)| divided by the number of such scalar roots, which is 2 at odd p, and 1,2,4 at p=2 for k=1, k=2, k≥3 respectively.

## Odd depth has a canonical reduction before any normal form is chosen

For even k, p^(−k/2)L₀ is fixed, stable and self-dual for the scaled form. At odd k=2m+1, put M=p^m L for any self-dual L, writing duals now for the standard pairing. Then M^∨=pM. Define the canonical mod-p state
  U=(pM∩L₀+pL₀)/pL₀.
It is a Lagrangian and the map L↦U is equivariant for Sp(L₀). Indeed A=pM∩L₀ has A^∨=(pM)^∨+L₀=M+L₀, by the dual-of-intersection identity for lattices over a DVR. The orthogonal complement of its reduction is the reduction of pA^∨∩L₀. But
 pA^∨∩L₀=(pM+pL₀)∩L₀=(pM∩L₀)+pL₀,
so the reduction is its own orthogonal complement. The full mod-p Lagrangian action is transitive, hence every orbit on unmarked states has at least ∏(p^i+1) elements. The lower bound is attained by taking M=L₀+p^−1 Ũ for a mod-p Lagrangian and L=p^−m M. These are order-stable, scaled-self-dual and form exactly one such orbit. Thus the same unmarked odd/even collapse survives in all symplectic ranks, without classifying every possible relative type.
