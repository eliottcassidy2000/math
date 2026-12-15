# The fixed Roth slope has a tunable hidden defect at simple roots

[Fourier's two-coordinate comparison](https://github.com/eliottcassidy2000/math/blob/35268d675e231f311073046dc9eafc1bb9f14051/research/roth_repaired_slope_two_coordinate_frobenius_defect_20261215.md) finds a first possible hidden order p−r at a simple rational unit root. Here are **all** possible orders for a fixed monomial repair, and an explicit way to choose them without changing its normalized slope read at any unit point. The tuned **powered** marks stay within the original outer window. No claim is made that the ordinary-coefficient comparison itself is a released row.

## Root-order classification, including when the first defect vanishes

Write D=t∂_t, L=Df/f, U=DH for the first carry. Suppose rational polynomial multipliers A_j, 1≤j≤r≤d, satisfy
```
Σ A_j D^j L = γ t^B    (γ ≠ 0).
```
Work at a good odd prime p>r+1 with squarefree reduction, nonzero γ, and unit denominators. Put
```
R_pow = U + Σ A_j(t)^p D^j U,
R_ord = U + Σ A_j(t) D^j U = U − γ t^B f(t)^p .
```
At a simple rational unit root a, put v=t−a. The leading term of D^j L is (−1)^j j! a^(j+1) v^(−j−1). Hence D^j U=−f^p D^j L has order exactly p−j−1. In addition A_j(t)^p=A_j(a)+O(v^p). Reducing the repair identity multiplied by f^(r+1) at the root shows **A_r(a)=0**, since only D^r L has its highest pole there.

If j* is the largest index with A_j(a)≠0, this implies j*≤r−1. Then
```
ord_a(R_pow−R_ord) = p−j*−1
lead = (−1)^(j*+1) j*! a^(j*+1) f′(a)^p A_(j*)(a).
```
No other term has that order: lower j are less singular, and multipliers vanishing at a bring at least p extra powers. If every A_j(a)=0, then **the order is exactly p**, with leading coefficient γ a^B f′(a)^p, supplied by −(R_ord−U). Thus the possible orders are p−r,…,p−2 and p itself; **p−1 never occurs** for this normalized monomial comparison. For r=1 only p occurs. The case j*=r−1 recovers the leading order p−r: differentiating the repair identity relates A_r′(a) to A_(r−1)(a).

## Choose the lower root values explicitly without changing the repair identity

Over Q let q=f/t^u, with u its initial axis exponent, so q has nonzero constant. Put N_j=f^(r+1)D^jL. At the roots of q, N_r is a unit in Q[t]/(q); each N_j for j<r vanishes there. Given arbitrary polynomials C_j modulo q for j<r, choose h_j of degree less than deg q representing
```
h_j ≡ (C_j−A_j)/N_r mod q .
```
Change the representatives by the exact syzygy
```
A'_j = A_j+h_j N_r      (j<r),
A'_r = A_r−Σ_(j<r) h_j N_j .
```
Every cross-term cancels in Σ A'_j D^j L. The new lower multipliers have values C_j at the roots and the top one still vanishes there. This changes the formal powered comparison without changing its ordinary identity, finite-field value at any unit point, or the shared unit derivative of the repaired carry on those points. It gives the following concrete choices:

- Set all C_j=0 to make every simple unit root have order exactly p.
- Set only C_s=1 for any 1≤s≤r−1 to give each simple unit root order p−s−1.
- More generally each rational root factor may get its own values by ordinary CRT over Q; conjugate roots must have equivariant prescriptions.

This is not a statement that every coefficient of the two-coordinate defect can be set independently, and leaves the prime-dependent constant of the carry unchanged as a separate problem.

## Denominators and outer charge

The recipe may be kept over Q with one fixed, already-unit denominator. At nonzero roots,
```
N_r ≡ (−1)^r r! (t f′)^(r+1) mod q .
```
Use an integer two-polynomial Bézout identity between q and t f′ to invert that power and take ordinary polynomial remainders modulo q. The denominators divide powers of the leading coefficient of q, the resultant Res(q,t f′), and r!. At every original eligible prime where f has full marked degree and squarefree reduction, these are units, since q then has nonzero roots and no repeated factors. An integral recipe is obtained by clearing those denominators, including scaling the base carry coefficient; dividing evaluations back by this unit recovers the stated normalization. This step adds no new prime exclusion to an already unit base repair.

In standard degree bounds deg N_j≤(r+1)d, so the new common multiplier degree is at most max(M,(r+2)d−1), where M was the old common degree. In particular for r≤d and the existing linear or quadratic-support repairs, it is bounded by d²+2d−1. The entire compensated derivative has effective order at most r+1≤d+1. These are no larger than the [general combined-mark bounds already paid by the original outer window](https://github.com/eliottcassidy2000/math/blob/main/research/roth_fixed_axis_bezout_repair_as_one_original_terminal_row_20261215.md). Thus changing this hidden local root profile is compatible with the paid powered marks, not just a formal gauge after evaluation. As in the [selector blocker analysis](https://github.com/eliottcassidy2000/math/blob/b7e25e903fcd1a3981925baafc8766ade218b95a/research/roth_fixed_axis_repair_selector_blocker_exact_height_budget_20261215.md), eligibility of the original repair is checked separately from merely fitting a row.

For a small example take any r=2 repair of a squarefree form. It has only two possible orders over simple unit roots, p−2 or p, and the syzygy chooses which by changing just A₁ modulo q. This is a different question from the [whole-torus root-report degree](https://github.com/eliottcassidy2000/math/blob/1b28317988a537dc4b5297d8154ce06c6c5c15e1/research/roth_fixed_axis_root_gate_exact_fourier_degree_binomial_extremizer_20261215.md): the values seen by that report are unchanged by this entire tuning.
