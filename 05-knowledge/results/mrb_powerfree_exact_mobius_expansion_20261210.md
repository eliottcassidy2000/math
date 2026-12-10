# Exact Möbius expansion of the balanced power-free MRB correction

In the [power-free MRB construction](mrb_powerfree_degree_and_renormalization_20261210.md), let B_r be the mean-zero corrected sum and M the ordinary MRB constant. Write L_j=r log j, γ for Euler’s constant, η(s)=(1−2^(1−s))ζ(s), and

    h(x)=exp(log(x)/x)−1−log(x)/x,
    H=Σ_(n≥1) h(n).

The logarithmic correction has separate, explicit terms at the exponential scales 2^(-r), 3^(-r), 4^(-r):

    B_r−M =
      (L_2²/2−γ L_2+H) 2^(-r)
      + (L_3 log 2−η'(1)) 3^(-r)
      − [L_2² ζ(2)−2L_2 ζ'(2)+ζ''(2)] 4^(-r)/2
      + O(r 5^(-r)).

The 4^(-r) term is **not** a Möbius contribution at d=4 (which is zero). It comes from the quadratic Taylor term on the d=2 rail. Reporting only the possible Möbius indices would miss it. This gives exact asymptotic constants of the chosen repair, not an irrationality criterion.

## Separate the even and odd blocks before taking limits

Let g(x)=exp(log(x)/x)−1. For odd m≥3 put

    O_m = Σ_(k≥1) (−1)^k g(mk),

and for even m≥2 put

    E_m = lim_(X→∞) [Σ_(mk≤X)g(mk) − m^(-1)Σ_(n≤X)g(n)].

In the original finite B_r−M use 1_[n r-free]=Σ_(d^r|n)μ(d). The exact mean correction satisfies c_r=−Σ_(d even)μ(d)/d^r. Consequently the complete expansion is

    B_r−M = Σ_(d≥3 odd) μ(d) O_(d^r) + Σ_(d≥2 even) μ(d) E_(d^r).

This interchange is justified even before using any expansion in r. At every cutoff the odd block is O((log m)/m) by the alternating bound, since g(mk) decreases. The finite even block is O((1+log² m)/m) uniformly in X: for X<m use the bound on the full sum to m; for X≥m expand the harmonic sums as below with errors O(1/Y) and O(log(2Y)/Y), Y=X/m, and use the absolute h bound. These bounds are summable across d for fixed r≥2. Thus no choice of independent renormalization constants for the separate even rails is being made.

The exact block formulas are

    O_m = [−log m·log 2 + η'(1)]/m + Σ_(k≥1)(−1)^k h(mk),
    E_m = [−(log m)²/2 + γ log m−H]/m + Σ_(k≥1) h(mk).

For the odd block use Σ(-1)^k/k=−log 2 and Σ(-1)^k log(k)/k=η'(1). For the even block the linearized truncated sum is m^(-1) times

    log m · (log(X/m)+γ) + ½log²(X/m)+γ_1 + o(1),

where γ_1 is the first Stieltjes constant, with the [standard convention](https://dlmf.nist.gov/25.2). Subtracting m^(-1)(½log²X+γ_1+o(1)) leaves the displayed logarithmic expression. The absolutely convergent h contribution gives the remaining terms exactly, and H itself equals Σ_(j≥2)(−1)^j ζ^(j)(j)/j!.

As r grows, the odd tail d≥5 is O(r5^(-r)) and the nonzero even tail d≥6 (μ(4)=0) is O(r²6^(-r)). Both estimates follow by comparison for the sums of (log d)^k/d^r, with at most the first integer as an extra endpoint term. In E_(2^r), use

    Σ_(k≥1) h(mk)
     = ( (log m)² ζ(2)−2 log m ζ'(2)+ζ''(2) )/(2m²)
       + O((1+log³m)/m³).

This is the Taylor remainder for h at the bounded argument log(x)/x, summed over k. The remaining part of O_(3^r) is O(r²9^(-r)). The signs μ(2)=μ(3)=−1 give the formula.

## Independent diagonal-derivative description

For Re s>1 let D_r(s) be the Dirichlet series of (−1)^n 1_[n r-free]+c_r. Factoring the r-free Dirichlet series into its odd part and the finite 2-power geometric series gives

    D_r(s) = ζ(s) · [c_r +
      (2^(1−s)−1−2^(-rs))/((1−2^(-rs)) ζ(rs))].

The bracket vanishes at s=1, removing the simple pole. The same series converges locally normally on Re s>1/r by partial summation using the signed O(x^(1/r)) estimate. Expand g(n) in powers of log(n)/n. The first term converges by this partial summation; the remaining terms are absolutely summable. Therefore

    B_r = Σ_(j≥1) (−1)^j D_r^(j)(j)/j!.

This identity is exact and checks the centering in two ways: by removing the pole in a Dirichlet series and by removing the drift in the original finite sums. It does not say that individual zeta derivatives in this series are known to be rational or irrational.
