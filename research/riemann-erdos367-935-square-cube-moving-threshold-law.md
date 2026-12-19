# Simultaneously large square and cubic marks in Erdős 367/935

Let P be the product of the individual B₂ parts in a fixed k-site window, and V the product of the individual B₃ parts, where B_r keeps p^a only if a>=r. Take natural density first for each threshold pair. For each fixed 0<θ<1, as T tends to infinity and U=T^θ,

    density(P>=T, V>=U)
       ~ K_k · T^(-1/2) U^(-1/6) · [log(T/U) log U]^(k-1),

    K_k = 2/[6^(k-1)((k-1)!)²] · ∏_p (1-1/p)^(2k) E[p^(E₂(p)/2 + E₃(p)/6)].

Here expectations are Haar on Z_p and E_r is the window exponent. This complements the [sequential cubic cutoff](https://github.com/eliottcassidy2000/math/blob/b9c752081fb49699532171d61a1d1a11c6a97712/research/heraclitus-erdos367-935-cubic-marks-inside-square-powerful-tail.md). It identifies the loss from spending a macroscopic part of the square threshold on the cubic mark: the square logarithm is log(T/U), not log T. If U>=T, the joint event instead equals V>=U since V divides P. No uniformity near θ=1 or finite-box extreme bound is claimed.

## Two carriers

By the CRT square-tail argument, the natural-density law comes from independent Haar variables at the primes. In the multiplicative monoid of pairs (P,V), the leading p-atoms for p>k are (p²,1) with probability k(1-1/p)/p², and (p³,p³) with probability k(1-1/p)/p³. Multiply each local law by

    (δ_(1,1)−p^(-2) δ_(p²,1))^(*k) (δ_(1,1)−p^(-3) δ_(p³,p³))^(*k),

with products interpreted as convolutions. The resulting signed product H converges absolutely in the norm weighted by P^(1/2)V^(1/6): at p>k both leading weighted atoms are k/p and cancel, all exponent a>=4 atoms cost O_k(p^(-4/3)), and the cross-products cost O_k(p^-2). Small-prime norms are finite because when one valuation grows all others stay bounded and the combined exponent weight has slope 2/3<1. Restore both carriers. They are independent unnormalized measures: the square puts d_k(m)/m² at (m²,1) and the cube puts d_k(l)/l³ at (l³,l³).

## Joint tail of the carriers

Write A(v)=Σ_{m²>=v} d_k(m)/m². Partial summation of the classical elementary divisor main term gives
    A(v) ~ v^(-1/2)(log v)^(k-1)/[2^(k-1)(k-1)!].
It also gives
    Σ_{l³>=Y} d_k(l)/l^(3/2) ~ 2 Y^(-1/6)(log Y)^(k-1)/[3^(k-1)(k-1)!].
Both have their corresponding upper bound with 1+log for arguments >=1, and bounded total mass for arguments <1. The two-carrier joint tail is Σ_{l³>=Y} [d_k(l)/l³] A(X/l³).

For fixed L>1 restrict first to Y<=l³<=LY. When X/Y and Y tend to infinity, the square asymptotic is uniform there, with log(X/l³) asymptotic to log(X/Y); after multiplying by l^(3/2) the second divisor tail applies, restricted to this interval. For l³>LY use the square upper bound with log X, then the tilted cube tail above LY. Along X=T/a, Y=U/b with fixed positive a,b, log X/log(X/Y) tends to 1/(1−θ), so the normalized discarded part has limsup O_{θ,k}(L^(-1/6)). Sending L to infinity proves the carrier asymptotic along every fixed shift.

For all a,b>=1, even when a>T or b>U, the entire carrier tail at (T/a,U/b) is bounded by
    O_k(T^(-1/2) U^(-1/6) a^(1/2)b^(1/6) (1+log T)^(k-1)(1+log U)^(k-1)).
Indeed bound A(X/l³) by a constant times X^(-1/2) l^(3/2)(1+log_+X)^(k-1), then use the second tail bound at Y. This yields the weighted dominating function for H. Its moment at (1/2,1/6) is exactly the Euler product displayed above; positivity follows from its finite norms and local positive factors. Dominated convergence completes the proof.
