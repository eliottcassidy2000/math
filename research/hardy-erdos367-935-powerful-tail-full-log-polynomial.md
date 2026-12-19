# Powerful-part windows: full logarithmic density polynomial

Extend the [fixed-window natural-density tail](https://github.com/eliottcassidy2000/math/blob/c084f957609fcdbd94b2e890af51d12e2e04eff3/research/riemann-erdos367-935-natural-density-powerful-window-tail.md). Let H(z)=∏p (1−p^(−2+2z))^k E[p^(z E_p)] be the analytic signed correction after extracting the k square carriers. For either sitewise or whole-window powerful part, the density above T equals

    T^(−1/2) Q_k(log T) + O_{k,ε}(T^(−1/2−ε)),
    0<ε<min(1/6,1/(2k)),
    Q_k(L) = Res_{u=0} H(1/2−u) ζ(1+2u)^k exp(Lu)/(1/2−u).

Thus the next coefficient relative to the leading constant is

    (k−1) [2(k γ + 1) − H′(1/2)/H(1/2)]

at log degree k−2. This is a full refinement in *natural density with a fixed cutoff taken first*. It is not a statement about a pointwise upper bound or a finite sample at variable threshold.

## Transfer of the polynomial

The usual [Piltz summatory polynomial and power-saving remainder](https://link.springer.com/article/10.1007/s11139-026-01422-5) express the sum of d_k up to x as Res_{s=1} ζ(s)^k x^s/s with error O(x^(1−1/k) times a fixed power of log x). Partial summation against m^−2, including an endpoint jump within the error, gives the tail of the square carrier:

    Σ_(m²≥V) d_k(m)/m²
      = Res_{s=1} ζ(s)^k V^((s−2)/2)/(2−s)
        + O_{k,ε}(V^(−1/2−ε)),  V>=1, ε<1/(2k).

At k=1 the corresponding elementary integer count gives the same formula. Set s=1+2u; the residue includes the Jacobian 2. In the convolution with the signed coefficients h(r), this produces H(1/2−u) as stated. To justify extending the main term to all r while the approximated tail is applied only to r<=T, choose ε<ε′<min(1/6,1/(2k)). The known absolute moment Σ|h(r)|r^(1/2+ε′) is finite. For r>T, the true square tail is bounded and the polynomial approximation is bounded by a constant times (r/T)^(1/2+ε); for r<=T the summed error is bounded by the same moment times T^(−1/2−ε). This proves the error without a Tauberian step. Expanding ζ(1+2u)=(2u)^−1+γ+O(u), the factor 1/(1/2−u), and H gives the two top coefficients.

## Triple comparison: an explicit factor at 2

For k=3, the whole-window and sitewise definitions differ only at p=2. The p² classes of the three offsets are disjoint, so the sitewise p=2 factor is

    F_s(z) = 1/4 + (3/2) S(z),      S(z)=(2^(z−1))²/(1−2^(z−1)).

For even starts the two outer offsets are even; one has valuation exactly 1 and its extra factor of 2 is retained only by the whole-window definition. Thus

    F_w(z) = 1/4 + (1/2+2^z) S(z).

Evaluating at 1/2, the ratio of the leading density constants is exactly

    C_whole / C_sitewise = (7+5√2)/(7+3√2) ≈ 1.25158.

Moreover the ratio of the actual two densities approaches this constant **from below**, because the coefficient of 1/log T in the ratio relative to its limit is −2 (log(F_w/F_s))′(1/2). This derivative is positive: writing c=1/2+2^z, the numerator of the derivative of F_w/F_s is c′ S F_s+(c−3/2)S′/4, which is positive at z=1/2. No large-prime local factors enter this comparison.

The derivative formula gives the relative correction −1.060812387…/log T. As a local check, direct enumeration of 262,141 starts below 2^18 gives a moment ratio 1.25149259 and derivative 0.52967358 before the coefficient −2; the exact derivative is 0.53040619… . This is a check of the local 2-adic factors, not a direct test of the rare-event asymptotic.
