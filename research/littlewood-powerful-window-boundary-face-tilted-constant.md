# Boundary cover faces retain an exact tilted arithmetic law

The [positive-face tail theorem](https://github.com/eliottcassidy2000/math/blob/438bc54eed948eacf99e604f4b005aa61d2de915/research/littlewood-powerful-window-positive-optimal-face-log-tail.md) leaves out sites whose optimal log share vanishes identically. Those coordinates need not vanish as *integer* powerful parts. Keeping them discrete gives the general leading constant and the limiting law of those marks.

As before Q={x≥0:Ax≥b} for a fixed 0–1 incidence matrix with no empty rows and positive row thresholds. Let α be min(Σx_i/2), P the optimal face, d=dim P. Write G for coordinates positive somewhere on P and F for the remaining sites. Then any relative-interior point of P is strictly positive on G. Regard P as a polytope on G, let L=span(P−P) in that space, and let J be the rows tight on all of P.

For a vector V of integer powerful-part values on F, define

    J_F(V) = ∫_{z∈L^⊥ : A_(J,G) z + A_(J,F) log V ≥ 0}
                  exp(−Σ_(i∈G) z_i/2) dz.

Here J_F at V=1 is the transverse integral of the positive-face proof. Define a probability law Q_F: tilt the prime-Haar law at each prime by the square root of the product of the G-site contributions, normalize separately at each prime, and retain the F-site outputs. Put E_G=∏_p(1−1/p)^|G| E_p[√(∏_(i∈G) B_(i,p))]. Then the full simultaneous natural-density tail is

    2^(−|G|) vol_d(P) · E_G · E_(Q_F)[J_F(V)] · T^(−α) (log T)^d · (1+o(1)).

The constant is positive and finite. Conditional on the event, the F-site integer vector converges in total variation to Q_F biased by J_F. Its limit is independent of the G-site log shares, which converge to uniform Euclidean volume on P. This is an exact leading constant for fixed site-wise powerful-part tests, not a pointwise claim for Erdős #367/#935.

## Why the hybrid carrier is integrable

Extract square carriers only at G. For some z₀>1/2 and any fixed 0≤β<1/2, the signed correction array h(r_G,V) is absolutely summable against (∏ r_G)^z₀ (∏ V)^β. The proof is the local cancellation from the positive-face theorem on G, and outside the offset diameter the contribution of F in the weighted local norm is O(p^(-2+2β)), summable. Inside that finite diameter range only one fixed site can have an unbounded p-adic valuation at a time. In particular no independence between G and F was assumed before taking this signed decomposition.

For a fixed (r_G,V), use the continuous log carrier on G and set w=log V. With t=log T, a relative-interior optimizer x₀, and y_G=t x₀+v+z, the tight rows give A_(J,G)z+A_(J,F)w≥0. Consider the larger cone of pairs (z,w) with this property, z∈L^⊥ and w≥0. The linear functional (Σ z_i+Σ w_i)/2 is positive on its nonzero elements: otherwise a short move from (x₀,0) is feasible and improves the optimum, or remains optimal but leaves the optimal face. Compactness gives a lower bound η(|z|+Σ w_i), for some η>0 that may be decreased to less than 1/2. Thus the integral in z is convergent and grows in w at most like exp((1/2−η)Σ w_i). The normalized v-section volume is bounded by O((1+|z|+|w|)^d) as before. Absorbing this polynomial into half the exponential margin gives a uniform bound O((∏V)^β) for β=1/2−η/2.

At fixed (r_G,V), the v-sections converge to P and the shifted continuous carrier picks up ∏√r_G. Their discrete counterparts have the same limit by the cell-mass comparison on G alone: shift the G coordinates by δ to enforce their lower grid corners, and discard fixed slabs only on G, since every G share is positive at the relative interior. The same 2^|G| upper comparison gives a uniform bound by (∏ r_G)^1/2(∏ V)^β. Hence marked dominated convergence applies, including summation over all V; it also applies to bounded tests of the rescaled v-section. Evaluating h at exponent 1/2 on G now leaves the positive measure E_G Q_F on V, by the local tilt identity. Normalizing proves both the tail and the marked conditional law.

## Two checks on the geometric kernel

For two overlapping windows, the optimal face consists of a simplex on the shared coordinates, with no exclusive log shares. There is one transverse direction, the sum of the shared logs. Both inequalities lower-bound it, so J_F(V)/J_F(1)=√min(V_left,V_right), where each exclusive quantity is its side's product. This recovers [the marked overlap law](https://github.com/eliottcassidy2000/math/blob/8df2af6be3c7e80ab4c8da662ed4a673f0186b16/research/littlewood-erdos367-935-overlap-marked-overshoot-limit.md) exactly.

For a star of pairwise tests with r≥2 leaves, the only optimal cover puts weight one at the hub and zero at every leaf. The transverse integral is 2√(min leaf powerful part), not the result of setting all leaf values to one. In general the frozen register survives through a cone integral rather than through independent scalar multipliers.
