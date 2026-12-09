# A norm-compatible inverse-quintic tower with its exact different

Use the [golden norm records](../golden_quintic_five_norm_record_20261204/README.md) as the depth-one datum, not as an assumption about higher degrees. Put t_0=3=phi²+phi^-² and choose t_r>2 recursively by D_5(t_r)=t_(r−1). Existence and uniqueness of the chosen real branch follow from D_n(z+z^-1)=z^n+z^-n for real z>1. Let K_r=Q(t_r), n=5^r, and pi_r=t_r+2.

The minimal polynomial of t_r is D_n(X)−3, of degree n. Indeed D_5 iterates compose to D_n and D_n(X)≡X^n mod5. The shift X=Y−2 gives a monic polynomial congruent to Y^n mod5 with constant −5, since D_n(−2)=−2. It is Eisenstein. Thus each level has a unique prime over 5, is totally ramified there, and pi_r is a uniformizer. Locally the integer ring is Z_5[pi_r]: the Eisenstein root is a uniformizer and successive residue digits in F5 express every integer as a convergent polynomial series in it.

The relative norm is exact:
\[
 N_{K_r/K_{r-1}}(\pi_r)=\pi_{r-1},\qquad N_{K_r/\mathbb Q}(\pi_r)=5.
\]
Indeed the relative minimal polynomial D_5(X)−t_(r−1) evaluated at −2 reads −pi_(r−1). This marks one uniformizer through the entire tower rather than choosing unrelated local roots.

For C_n defined by (z^n−z^-n)/(z−z^-1) at X=z+z^-1, direct identities are D_n'=n C_n and (X²−4)C_n²=D_n²−4. At t_r the right side equals 5. The absolute norm of t_r²−4 has magnitude 5, by evaluation at 2 and −2. Therefore the polynomial discriminant has magnitude
\[
 5^{nr+(n-1)/2}.
\]
There is no index at 5 by the local integer-ring assertion, and no index at another prime since it does not divide the polynomial discriminant. Thus Z[t_r] is the full global integer ring, and the displayed discriminant is the field discriminant in absolute value. At r=1 it recovers 5^7=78125. In normalized uniformizer units the absolute different exponent is nr+(n−1)/2; transitivity gives relative different exponent n+2 at the r-th step. The absolute and relative exponents are not just degree ratios: they measure the increasing defect of undoing the same quintic return.

At residue level all these inverses can look like the same scalar, but at every depth a new totally ramified field is needed to undo the return to trace 3. This distinguishes the trace-three inverse tower from the finite polygon trace-two gluing in the main note and from the forward determinant-one matrix chart. It supplies an exact norm-compatible ramified test tower, not descent to a finite absolute coefficient object or a solution of the global trace problem.
