# The displaced Ferrers crossing has a log-phase distribution

In the [balanced seam calculation](https://github.com/eliottcassidy2000/math/blob/a2c86a359710327cd73281da5e88954522b09a27/research/hadamard-ferrers-balanced-jump-strict-residual.md), let b_n be any true crossing in the fixed local band and b_* the exact first-tail balance. Use h=(3/8)^n, beta=log_3(8), and let q_+=Q(v+)/8. Define the multiplicatively periodic function P(x)=Qhat(x)/x^beta, where Qhat extends Q positively by Qhat(3x)=8 Qhat(x), and set x0=3q_+. The normalized displacements (b_n-b_*)/h^beta have the empirical law of

    x0^beta P(Theta)/16, with Theta distributed as dtheta/(theta log 3)
    on [1/3,1].

This law is nonconstant; its mean equals x0^beta/(16 log 3) times integral_(1/3)^1 Q(u) u^(-beta-1) du. No selection of a particular local zero is needed.

Proof. Let theta_n represent x0 h modulo powers of 3. Along any subsequence with theta_n tending to a continuity point theta in the fundamental phase interval, for b=b_*+d h^beta with bounded d, both 3hb and 3h(B-b) are x0 h(1+o(1)), as are 3h(B-b+z) uniformly for z=O(h^beta). Leading-digit scaling and continuity at theta give

    Q(3hb)/h^beta -> c=x0^beta P(theta),

and the same for all other relevant quantile arguments. In the exact signed J term, the signed distance between its two arguments is -6h*d*h^beta(1+o(1)), since B'(b)=O(3^(-n)h). The term divided by h^(2 beta) tends uniformly in bounded d to -dc. Rescale z=h^beta y in the positive strip. The strip divided by h^(2 beta) tends to 4 integral_0^infinity [c/8-y/2]_+dy=c^2/16, by bounded support. The crossing equation therefore forces d->c/16.

For empirical convergence, Q is monotone on a compact interval and for any eta>0 there are only finitely many jumps larger than eta. Outside small neighborhoods of these jumps and the phase wrap, oscillation over sufficiently small intervals is at most O(eta); this follows by compactness and the one-sided limits. The preceding approximations are uniform on that complement up to O(eta). The sequence theta_n equidistributes for logarithmic phase since log_3(8) is irrational. The discarded neighborhoods can have arbitrarily small logarithmic mass. This proves convergence against every continuous bounded test of the normalized displacement. Finally P has genuine unequal one-sided limits at an interior jump, so the displayed law cannot be a point mass.

Synthetic Ferrers transport only.
