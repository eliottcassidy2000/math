# Arbitrary mixed palettes on the tetrahedral K4 mask bank

[Hardy's abelian Smith obstruction](https://github.com/eliottcassidy2000/math/commit/4dee4fda81c15bad74234d1eae84e5ccf2493cc1) and [the nonabelian regular-palette count](https://github.com/eliottcassidy2000/math/commit/6850ed0e9fb65f66b69a90faf458f7b1aa704159) concern the three Hamiltonian masks of K4. For arbitrary finite palettes X1,X2,X3 acted on by a finite group Γ, their three counts are independent **exactly when the common quotient Γ/(K1 K2 K3) has odd order**, where K_i is the action kernel on X_i. Here is an exact test-function formula that also reads all mixed moments.

## The square is the extra gluing relation

Gauge the three edges incident to vertex 1 to the identity. The remaining oriented transports x,y,z on 23,24,34 are independent uniform. The three mask holonomies (up to cyclic conjugation or inversion, neither of which changes a fixed-point count) are xz, yz⁻¹, x⁻¹y. Write a=xz and b=yz⁻¹. Then a,b,z are independent uniform and x⁻¹y=z a⁻¹ b z, which is conjugate to a⁻¹ b z². Every pair of mask counts is independent by the forest-overlap theorem.

For test functions f_i on counts, let F_i=f_i∘chi_i, with chi_i the palette permutation character. If F_i has normalized irreducible character coefficient A_i(rho), then

    E ∏ f_i(Z_i) = Σ_rho A_1(rho) A_2(rho) A_3(rho) ν_rho / d_rho²,

where d_rho is irreducible degree and ν_rho = E_z chi_rho(z²) is its Frobenius–Schur indicator. To see the product, average the third character at a⁻¹ b z² first in z. The central average of rho(z²) is scalar ν_rho/d_rho. The remaining triangle average is the product-one formula of the [parallel-path mask circuit](https://github.com/eliottcassidy2000/math/commit/897c09b80779256c52a5957a9b3a98c999eccfbd): each surviving character contributes a further factor 1/d_rho. Inverse choices or dual conventions make no difference: each F_i is invariant under inversion, and nonzero ν occurs only in the self-dual terms. The trivial term is the independent prediction.

## The common quotient controls independence

As each F_i factors through Γ/K_i, surviving irreducibles factor through the common quotient Q=Γ/(K1K2K3). If |Q| is odd then squaring is a permutation of its elements: an inverse is raising to an exponent inverse to 2 modulo |Q|. Hence the average of a nontrivial irreducible character of Q on squares is zero. The full test-function law factors.

Conversely choose f_i to be the indicator of the maximal count |X_i| (equivalently, the holonomy belongs to K_i). For each irreducible factoring through Q its coefficient is d_rho |K_i|/|Γ|. Dividing by the product of the three marginal maximal-count probabilities yields

    Σ_(rho irreducible of Q) d_rho ν_rho
      = E_(q in Q) chi_regular(q²)
      = |{q in Q : q²=1}|.

An even group has a nonidentity element of order two, so the ratio is then strictly greater than one. For example, with Γ=S3 and its natural, sign, and sign actions the common quotient is C2: the maximal events have probability 1/12 instead of the independent 1/24. With S3 acting naturally on all three masks the common quotient is S3 itself, so the maximal-event ratio is four. These are tests on the same bare tetrahedral bank, not on the parallel-path circuit (where every nontrivial common quotient obstructs independence, even at odd order).

The [wired tensor hexagon](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) similarly distinguishes individually consistent local reads from a cycle constraint; the [cycle/cut sandpile observer](https://github.com/eliottcassidy2000/math/blob/f73d0675ee86ddae5e1a7979cb22f0d2486fc0af/07-reflections/three-avenues-even-graph-cycle-sandpile-cut-zeta-spectrum-through-the-observer-opus-20260630.md) supplies the marked-root gauge viewpoint; the [odd-cycle Burnside ledger](https://github.com/eliottcassidy2000/math/commit/6e85ac32e58e41d8a84f62121d03547ebc7e4981) reminds us to distinguish a raw multiplicity from the named action that generates it. These analogies do not establish anything about prime adjacency.
