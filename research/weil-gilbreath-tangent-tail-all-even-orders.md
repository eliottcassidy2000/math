# Tangent-total tails have no odd correction at any order

This extends the [fourth-order weighted tail](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md). In the analytic tangent-lane model the disappearance of the third-order relative tail term is the first instance of an exact reflection, not an isolated cancellation. The argument uses the [two adjacent counts](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) and the [positive cell kernel](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md). It is a Gaussian/analytic model result, not a prime assertion.

## Signed reflection through the shifted switch

Write g(z)=Mz−Δ(z), assume g is real analytic at s with a double zero and positive quadratic coefficient, and write

    g(s(1+x))/α = x² + ηx³ + θx⁴ + κx⁵ + νx⁶ + …,  α=−s²Δ''(s)/2>0.

On cell [sk,s(k+1)] set v=1/(k+1/2), u=U/s−k, w=u−1/2. Divide the two competing kernel costs by α v to get

    L(u,v) = Σ_(j≥2) g_j u^j v^(j−2) (1−v/2)^(1−j),
    R(u,v) = L(1−u,−v),

where g_2=1, g_3=η and so on. The equality follows by the signed substitution of the upper active count; it would be lost if the branch switch were fixed at the midpoint. At v=0 the difference L−R equals 2u−1. For small signed v the derivative in u stays positive uniformly, and the analytic implicit function theorem gives a unique switch σ(v), with σ(−v)=1−σ(v). In particular the switch displacement has only odd powers in the reciprocal midpoint v.

For a fixed real exponent q define F_q(v) to be the integral over u∈[0,1] of min(L,R)(1+vw)^−q. Integrate the two analytic branches up to and after σ(v) to see that F_q is analytic. The substitution (u,v)↦(1−u,−v) preserves the weight and swaps the branches, hence F_q(−v)=F_q(v). This proves that all odd Taylor coefficients of the normalized centered-cell integral vanish. Smooth g gives the corresponding finite-order version to the extent allowed by its Taylor remainder.

At tangent totals the exact signed curvature identity is −∫ f''(U) H(U) dU. With f(U)=U^−p and q=p+2, a cell contributes −α s^(−p−1)p(p+1) n^(−p−3) F_q(1/n), where n=k+1/2. Applying the midpoint Euler–Maclaurin expansion to each even term shows that the entire tangent-total tail has only powers k^(−p−2−2j). This is an asymptotic series, not a claim of convergence for the summed Euler–Maclaurin series.

## Sixth-order coefficient without computing the cubic switch displacement

Write [v²ⁱ] F_q = F_(2i); F_0=1/12 and F_2 is the fourth-order note's B_p. Put C=−(1+η)/8 so σ(v)=1/2+C v+O(v³). Let A_i(u) be [v^i]L(u,v), and use the rising factorial (q)_i. Then

    F_4 = 2 ∫_0^(1/2) Σ_(i=0..4) (−1)^i(q)_i w^i A_(4−i)(u)/i! du
          + (2/3) d21 C³ + d12 C² + 2 d03 C,
    d21 = 1/2 + 3η/2 − q,
    d12 = 1/4 + 3η/4 + θ/2 − q(1+η)/8,
    d03 = (1+3η+3θ+κ)/32.

Here A_4=u²/16+ηu³/2+3θu⁴/2+2κu⁵+νu⁶, and the other A_i follow directly from L. To see the correction, subtract the two weighted branches. Their difference is odd under (w,v)↦(−w,−v). Its linear part is 2(w−Cv) and its cubic part is 2(d21 w²v+d12 wv²+d03 v³). The correction to fixed-midpoint integration is the integral of this signed difference from w=0 to σ(v)−1/2. The linear part supplies −C²v², already included in F_2; the cubic supplies the displayed v⁴ term. Extending the integration endpoint by O(v³) changes the answer only at order v⁶, since the linear part vanishes at w=Cv. Thus no cubic switch coefficient is needed for F_4.

After stripping the common negative prefactor, the coefficient of k^(−p−6) in the tail is

    F_4/(p+6) − (p+5)F_2/24 + 7(p+3)(p+4)(p+5)F_0/5760.

These last two terms use the midpoint corrections B_2(1/2)=−1/12 and B_4(1/2)=7/240. As a check, with exactly quadratic g and q=0 the integral is 1/[6(1+sqrt(1−v²/4))], whose first coefficients are 1/12, 1/192, 1/1536, as above.

Archive transfers: [marked beta offsets](https://github.com/eliottcassidy2000/math/blob/300475037de282dfc5ef1119961019c1c2795a73/research/gilbreath-full-cube-testing-second-order-offset.md) suggest expanding at the moving switch, not the nearest integer; [the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates matching frames from the cost left after gluing; [the signed Markov bank](https://github.com/eliottcassidy2000/math/blob/97c3264e3b58f9e129d1707c2c74e4acda563d95/research/weil-terminal-gilbreath-markov-bridge-exact-rates.md) is a separate setting where a marked reflection cancels an entire family, not just its first moment.
