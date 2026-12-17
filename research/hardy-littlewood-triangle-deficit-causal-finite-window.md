# A causal finite-window Hardy–Littlewood test with a sharp square-root inverse

This changes the probe, not the arithmetic input of the [forward overflow test](https://github.com/eliottcassidy2000/math/blob/f3072703f7c073a53ee9483a035d0b96d57361fa/research/gilbreath-overflow-optimal-noisy-inverse-and-single-twin-window.md). Fix any h>0 and let A(X) be the cumulative actual twin-prime count and V(X)=2 C_2 integral_2^X (log u)^(-2) du. Put f(t)=A(exp t)/V(exp t)-1. Define the past-only reading

    B_h(t) = integral_0^h exp(-u) f(t-u) du.

Then B_h(t)→0 is equivalent to the triangle deficit being o(N²). It requires only a finite multiplicative window [exp(t-h), exp(t)] and has inverse of order one, not two. In particular the worst-case count error is of square-root order in a uniform error envelope, as opposed to a cubic-root bound for the forward overflow kernel. This is a new test, not a stronger inverse for that same kernel.

## Exact inversion and stability

Distributionally (D+1) B_h(t)=f(t)-exp(-h) f(t-h). Iterating J times gives

    f(t) = (D+1) sum_{j=0}^{J-1} exp(-jh) B_h(t-jh) + exp(-Jh) f(t-Jh).

Consequently a single finite window shape suffices: no second incommensurate window, and no query of a future twin count. To quantify, it is convenient to extend f by zero below a fixed t0 and use the true model above t0. Write E_T=sup_{s≥T}|B_h(s)|. Since A(X)≤X, |f(s)|≲(1+max(s,0))², and hence sup_{s≤T}|B_h(s)|≲(1+T)² for T large. In the infinite past iteration the geometric weights sum. At every t≥T+2, the sum H of the shifted B_h's obeys

    sup_{|s-t|≤1}|H(s)| ≲_h E_T + (1+T)^2 exp(-(t-T)).

Indeed all shifts staying above T use E_T, and the omitted weight is ≲_h exp(-(t-T)); remaining shifted readings are bounded by the preceding polynomial. Also (D+1)H=f. For a normalized nonnegative smooth bump on either side of t of width δ≤1 the mean of f is O_h((E_T+(1+T)^2 exp(-(t-T)))/δ), by integration by parts. Because A(exp t) is nondecreasing and (log V(exp t))' is bounded, the forward mean of f+1 is at least exp(-Cδ)(f(t)+1), and the backward mean at most exp(Cδ)(f(t)+1). These inequalities hold at right-continuous jumps. Take δ the square root of the displayed error (when small). This gives the square-root count bound; the tournament deficit bound is linear in that error, up to the board's O(V(exp t)^(-2)) rounding term. If B_h tends to zero, first hold T fixed and let t tend to infinity, then take T arbitrarily large. The reverse direction follows from the bounded mass of the finite window.

There is also a recurrence-free calculation of H: it is the full causal exponential filter, obtained by partitioning its past into h-blocks. Each block ends at a queried log knot. At t itself the forward bump uses a small number of readings to the right of t as in any symmetric error envelope, but *each* reading uses only its own past.

## No blind harmonics, and sharpness for count models

The multiplier on exp(iωt) is (1-exp(-(1+iω)h))/(1+iω). Its numerator has magnitude between 1-exp(-h) and 1+exp(-h), so the same fixed window has no real zero, including at the usual box-window harmonics. For f(t)=c cos(ωt)/ω, with c sufficiently small, V(exp t)(1+f(t)) is eventually increasing and its derivative in X is O(log^(-2)X). Rounding down at integer X gives a legitimate monotone count model with at most one count per integer and error O(1/V(X)); at arbitrarily late oscillation peaks this is negligible. Thus |B_h| has size comparable to ω^(-2) for an error of size ω^(-1) in the count ratio. A better exponent for this probe needs genuinely arithmetic information, not just monotonicity. The actual prime estimate B_h→0 remains open.
