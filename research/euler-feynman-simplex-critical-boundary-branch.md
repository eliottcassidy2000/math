# One marked critical point hits all sphere divisors at once

For the [simplex sphere family](https://github.com/eliottcassidy2000/math/blob/2b7be63af07978bd6dc3756667bd7801d3195827/research/euler-feynman-sphere-all-proper-minors-pass.md), put t=δ, and choose generic nonzero complex exponents ν_i with s=Σν_i≠0. For t≠0, the logarithmic critical equations on the complement are

    Σ_i ν_i(y−c_i)/D_i(y)=0.

There is exactly one analytic germ of critical points on the scale y=t u with u bounded and all limiting ratios D_i(y)/t nonzero. Its first coordinate is

    y = t (m−1)/(2s) Σ_i ν_i c_i + O(t²),
    D_i(y)/D_j(y) → ν_i/ν_j.

Thus the reaching point is lost in the ordinary y-chart, but the normalized face coordinate (D_i/t) preserves the full relative approach. At t=0 the finite slopes distinguish exponents having the same sum s. This is a concrete boundary mark of the kind suggested by [the critical-point and Landau comparison in Stawinski–Sturmfels, §§3–4](https://arxiv.org/pdf/2612.20760).

Proof. Write h_i=1−2 c_i·u+t(u·u), so D_i(tu)=t h_i. For u∈H (the span of the simplex), at t=0 the rescaled equation is Σ_i ν_i c_i/h_i=0. The only relation among the c_i is their equal-coefficient sum, so the ν_i/h_i must all be equal. Since Σ_i h_i=m, we get h_i=mν_i/s. The unique solution in H is u₀=(m−1)/(2s)Σ_iν_i c_i. Its linearization on H is −2 Σ_i (ν_i/h_i²)c_i c_iᵀ. This is invertible: if the image of a vector is zero then (ν_i/h_i²)c_i·v is constant in i; summing c_i·v=0 implies that constant times Σ_i h_i²/ν_i=m²/s is zero. Hence v=0. The analytic implicit function theorem gives the unique germ in H. Orthogonal projection of the original rescaled equation onto H^⊥ shows u_⊥=0 for t≠0 nearby, because Σ_iν_i/h_i→s≠0. This also admits no additional bounded-slope germ with nonzero limiting denominators.

This is an explicitly delimited first-hit certificate, not a claim that every escaping critical point in every family has bounded first-order slope. It gives a testable connection to the earlier distinction between a Collatz crossing mark and a later shared cell: recording only the common endpoint forgets the entire relative approach. The signed Euler drop of one in this same example is proved separately; it is not used to infer the existence of the analytic branch.
