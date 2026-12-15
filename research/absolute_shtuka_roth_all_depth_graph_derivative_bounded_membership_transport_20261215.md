# All-depth compensated Roth derivative transports the bounded rows

The [length-two compensated derivative](https://github.com/eliottcassidy2000/math/blob/40d6f39b85cbbfa7464b50313a4ae4c0375a58b1/research/absolute_shtuka_roth_compensated_axis_derivation_exact_weight_toll_20261215.md) extends to *every* Witt depth. It does more than preserve unrestricted ideals: it transports the published finite recursion with an explicit shift of each discounted cap, without changing the marked generators. No unchanged-cap result is asserted.

## Universal first-order shift

Let q_i(w) be the derivative of the i-th Witt coordinate of w+[T] in T at zero. The universal integral formulas give q_0=1 and

  q_i = −Σ_{j<i} w_j^{p^{i−j}−1} q_j   (i≥1).

Indeed differentiate the integral i-th ghost identity at zero and divide the complete identity by p^i before reducing. Thus q_i is homogeneous of head-normalized Witt degree (p^i−1)/p^{n−1} at depth n.

On the ring of dual numbers in char p take ε²=0. Teichmüller multiplicativity gives [ε]²=0. For the graph Z=F(X,Y), put G=X F_X(X,Y) as a Witt polynomial. Apply the substitution

  X ↦ X + [ε]X,    Y ↦ Y,    Z ↦ Z + [ε]G.

Then F(X+[ε]X,Y)=F(X,Y)+[ε]G as an identity in the Witt ring, not merely after imposing the graph. Therefore the whole Witt difference Z−F(X,Y) is fixed, coordinate by coordinate, in the ambient ring. Also [ε]X=[ε x₀] because its positive coordinates are zero, and similarly [ε]G=[ε g₀]. Writing D for the coefficient of ε gives

  D x_i = x₀ q_i(x),   D y_i=0,   D z_i=g₀ q_i(z),

where g₀=x₀ f_x(x₀,y₀). At i=1 this reproduces the donor correction and the output correction −g₀ z₀^{p−1}. The derivation preserves the named raw/head axis ideals and all powered-head factors; it is not generally valid to set the donor coordinates to zero.

## Weight and finite filtration

Use balanced slot weights 1,1,d−κ, as in the endpoint comparison of [M10391](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L35-L68), restored by λ if desired. Inputs cost zero; every output update has weight
  d/p^{n−1} + (d−κ)(p^i−1)/p^{n−1}
  = weight(z_i) + κ/p^{n−1}.
Thus D raises the discounted bound by at most δ=κ/p^{n−1}. The ordinary degree on all three slots must also be tracked: the output update has ordinary degree (d+p^i−1)/p^{n−1}, for an increase η=(d−1)/p^{n−1}. Both shifts are needed in the bounded recursion; the inputs incur neither.

For the published [two-stage recursion](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101), distinguish the output ordinary cap k, the ordinary multiplier cap k, and the cap defining the fixed substituted relation image. Keep the relation cap fixed: its image is killed pointwise because the Witt relation itself is unchanged. The two stage pairs are powered-head monomials (or 1), likewise killed at n≥2. Under D raise output and multiplier ordinary caps to k+η and all discounted caps to γ_j+δ. Induct on the layers: on a displayed product D(A B)=(D A)B+A(D B), the stage factor and relation summands of A differentiate to zero, the previous null summand is accounted for inductively, and D B lies in the enlarged ordinary multiplier space. The same enlarged parameters work for every branch, hence for the intersection and the final output cutoff. If the formal parameter is integral, round only the ordinary cap up at the end; the polynomial intermediary uses real weighted cutoffs. For the j-th repaired jet combination the proof gives shifts at most jη,jδ, by iteration, with the relation cap still unchanged. Restoring λ multiplies δ by λ, not η.

In particular local chart transport of the *bounded* rows is proved with these two shifts, and the ordinary cap is not silently held fixed. Whether the chosen released parameters can afford the shifts, or can absorb a named cancellation without buying the full shifts, remains a separate numerical and proof-level check. This note does not claim a terminal witness, new Roth bound, or an absolute shtuka.

Archive: [componentwise Witt derivative budget](https://github.com/eliottcassidy2000/abstract-structures/commit/6a0f9eab86763b99a137249ea9eef88d1c902878), [marked exponent staircase](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6), [ordinary Frobenius common-axis criterion](https://github.com/eliottcassidy2000/each-problem/commit/7d35f5737aedd96e136e4db9de9c0ba329ecbe48), and [independent axis-scheduling numeral](https://github.com/eliottcassidy2000/numerology/commit/28ba881ed37dee1c9e25018a30f47af632733b33).
