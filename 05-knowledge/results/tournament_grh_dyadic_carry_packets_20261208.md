# Deterministic shrinking dyadic packets for tournament GRH

This uses the legal address / unresolved carry distinction from the [Collatz packet work](snaky_collatz_carry_shortest_42_and_three_rails_20261208.md) to sharpen the [Gaussian tournament criterion](gaussian_sparse_tournament_grh_20261208.md). No Collatz conjecture is assumed or deduced. The result is equivalent to GRH, not a proof of GRH.

## Statement

For primitive Dirichlet characters \(\chi\) (including the trivial character of conductor 1), start with the previous real residue window
\[
W(u)=(1-u/2)_+-2(1-u)_+,\qquad
M(s)=\int_0^\infty W(u)u^{s-1}\,du=\frac{2^s-2}{s(s+1)}.
\]
Put \(G_\chi(t)=(g_\sigma*D_\chi(e^\cdot))(t)\) for \(D_\chi(X)=\sum_n\Lambda(n)\chi(n)W(n/X)\) and Gaussian of any fixed variance \(\sigma^2>0\). Normalize \(F_\chi(t)=e^{-t/2}G_\chi(t)\), and write \(\Delta F(t)=F(t+\log2)-F(t)\). In raw height this is the difference \(G(t+\log2)/\sqrt 2-G(t)\), divided by \(\sqrt X\).

Let \(T_j=j\log 2\), \(r_j=2^{-\lceil a\log_2(2+T_j)\rceil}\) for any fixed \(a>0\), and \(N_j\) the first power of two at least \(cT_j/\log(2+T_j)\), for any fixed \(c>0\). Sample \(\Delta F_\chi\) at the dyadically named points
\[
T_j+\ell r_j/N_j,\qquad 0\le\ell<N_j .
\]
Then the following are equivalent:
1. Dirichlet GRH.
2. The carry packets are bounded uniformly in \(j,\ell\), for each fixed primitive \(\chi\).
3. With \(\Delta F_\chi\) replaced by \(F_\chi\), the same boundedness holds.

In fact, for either stream the limsup of \(\log(1+|\text{sample}|)/T_j\), maximized over the packet, equals
\(b_\chi=\max(0,\sup_\rho\Re\rho-1/2)\).
The center of each packet can move by any uniformly bounded amount in log height, independently at each scale. Integer heights are not needed: the original ramp has well-defined real dilations. At fixed conductor the character tests are equivalently bounds for the square norm of the vector in the primitive-conductor projection, which uses only real signed residue coordinates. This is not a conductor-independent assertion.

## Spectral separation

Mellin inversion and shifting the Gaussian-damped contour to \(\Re s=-1/4\) give
\[
F_\chi(z)=-\sum_\rho m_\rho M(\rho)e^{\sigma^2\rho^2/2}e^{(\rho-1/2)z}
+E_\chi(z).
\]
Here \(\rho\) denotes a distinct nontrivial zero, \(m_\rho\) its multiplicity. The principal pole at \(1\) vanishes since \(M(1)=0\). Any enclosed contribution at \(0\) and the left contour give \(E_\chi(z)\ll_\chi (1+|z|)e^{-\Re z/2+C(1+|\Im z|^2)}\) for \(\Re z\ge1\); at the left contour use polynomial growth of the logarithmic derivative from the functional equation. The residue sum and complex estimates follow from Gaussian decay and the usual Dirichlet zero count. See [Li on the Dirichlet explicit formula](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-48/issue-2/Explicit-formulas-for-Dirichlet-and-Hecke-L-functions/10.1215/ijm/1258138394.pdf).

The multiplier of the carry \(\Delta\) is \(2^{\rho-1/2}-1\), nonzero whenever \(\Re\rho>1/2\). The same remains true for any nonzero polynomial in dyadic translation whose roots lie on the unit circle, e.g. three nested dyadic differences or the difference of two 27-step-separated phases. A mode exactly on the line can disappear: this is harmless for detecting the bad half-plane, not for reconstructing a critical-line zero list. Also \(M(\rho)\ne0\) in the open strip. Thus the Laplace transform on \(t\ge1\) has a genuine pole at every bad exponent \(w=\rho-1/2\). The sum of simple fractions converges normally off the poles by Gaussian decay. The transform of the error is analytic for \(\Re w>-1/2\). This argument does not require a rightmost zero to exist.

For either stream \(U\) we have
\[
|U(z)|\ll_\chi \exp(b_\chi\Re z+C(1+|\Im z|^2)).
\]
Under GRH this is already bounded on the real axis. Conversely write \(b=b_\chi>0\) and suppose the sampled exponent is \(d<b\).

## Extrapolation from an aperture that shrinks polynomially

Take any fixed \(0<\eta<c\) with \(d+a\eta<b\). From the available mesh keep \(n\sim\eta T/\log T\) evenly separated samples, spacing at least a constant times \(r_j/n\); taking every \(\lfloor N_j/n\rfloor\)-th point works. Interpolate \(U\) there by its degree-\((n-1)\) polynomial \(P\).
On the entire octave \([T_j,T_{j+1}]\), the Lagrange weights have total absolute value at most \((C/r_j)^n\). This follows by bounding the denominator for node \(k\) below by the spacing to power \(n-1\) times \(k!(n-1-k)!\).
The contour formula for interpolation error on the circle about the packet center of radius \(\sqrt n\) gives, uniformly on the octave,
\[
|U-P|\le \exp(bT-\tfrac12n\log n+O_\chi(n+\sqrt n)).
\]
Indeed the numerator nodal polynomial is at most \(C^n\), the denominator on the circle at least \((\sqrt n-C)^n\), and the bound on \(U\) there is \(e^{bT+O_\chi(n+\sqrt n)}\).
Consequently the full-height exponent is bounded by
\[
\max(d+a\eta,\; b-\eta/2)<b.
\]
That contradicts a Laplace pole with real part larger than this maximum. It is not necessary to assume zeros on the extremal line are isolated from all other real parts. It is essential that polynomial extrapolation and its contour error are bounded **separately**: extrapolating the truncation error as if it were extra sample noise can lose the entire aperture gain.

## Which part of the Collatz analogy transfers?

A legal parity word identifies an address, not a real retreat estimate. Here the power-of-two skeleton identifies the height, but looking at the station alone need not distinguish phases. The finite dyadic packet keeps a shrinking neighborhood of the unresolved phase, and the signed carry operator kills common components without killing a mode growing strictly faster than the square-root scale. The formal switch is only the observation rule. The prime cancellation is not created by that rule.

The open estimate is now a deterministic packet bound in the original arithmetic coordinates. For fixed conductor, compare the diagonal and the prime-pair residual in the [original-window model](tournament_grh_prime_pair_model_original_window_20261208.md), but with the actual Gaussian carry window. The required bound is on their combined energy at the named stations, not on unsigned row weights. One must recompute the model for this new window before transferring constants; no residual estimate for it is claimed here.
