# A turning-point factor removes the polynomial loss in Gaussian minimax

Let M_d=min ||e^(−x²/2)P||∞ over real monic polynomials P of degree d. There are absolute constants c,C>0 such that
```
c (d/(2e))^(d/2) ≤ M_d ≤ C (d/(2e))^(d/2)     (d≥1).
```
In particular the error in [Shannon's logarithmic estimate](https://github.com/eliottcassidy2000/math/blob/a16862bb6ac87c722b8d91355292dfbcd9911d99/research/shannon-principia-gaussian-minimax-growing-log-scale.md) is O(1), not O(log d). This does not identify the limiting multiplicative constant. In the [growing-extra-degree carry window](https://github.com/eliottcassidy2000/math/blob/51f507b0b767b38f8b51f5ce64cce739e0d7a773/research/principia-high-cap-growing-extra-degree-gaussian-minimax.md) it removes the log-degree uncertainty in the logarithm of the cap correction.

Write H_n for the monic physicists' Hermite polynomial and f_n(x)=H_n(x)e^(−x²/2), with N_n=||f_n||₂. The [Hermite identities](https://dlmf.nist.gov/18.3) give N_n²=√π·2^(−n)n! and f_n″+(E−x²)f_n=0, E=2n+1. Shannon's orthogonality pairing already gives M_d≥N_d/[√(2π)(2d+1)^(1/4)], which by Stirling proves the desired lower estimate.

## Upper estimate with an endpoint-vanishing multiplier

For d≥2 take n=d−2 and use the monic trial polynomial P_d(x)=(x²−E)H_n(x). We claim
```
sup_x |(x²−E) f_n(x)| ≤ C E^(3/4) N_n.
```
By parity it suffices to take x≥0. On the allowed interval 0≤x≤R=√E consider the oscillator energy J=f_n′²+(E−x²)f_n². Its derivative is −2x f_n², so J(x)≤J(0). The origin values yield J(0)≤C√E N_n². Explicitly, for n=2m the ratio f_n(0)²/N_n² is binom(2m,m)/(√π·4^m)=O((m+1)^−1/2), and f_n′(0)=0. For odd n, f_n(0)=0 and f_n′(0)=n f_(n−1)(0), while n² N_(n−1)²/N_n²=2n. Thus |(E−x²)f_n|≤√E√J(0) on the allowed interval.

For n≥1 evaluate at R−1 to obtain |f_n(R−1)|≤C N_n, since E−(R−1)²=2R−1. Then |f_n(R)|≤C E^(1/4)N_n by the derivative bound |f_n′|≤√J(0). Beyond R, f_n is positive and decreasing: it is eventually positive by its leading coefficient and tends to zero, so a last zero at or after R would give a positive convex function to its right with zero endpoints (at that zero and at infinity), impossible. Its derivative cannot become positive while it is positive, convex and tends to zero. On [R,R+1], x²−E≤2R+1, giving the same required bound. On x≥R+1 the equation gives f_n″≥(2R+1) f_n, so
```
f_n(x) ≤ f_n(R+1) exp(−√(2R+1)(x−R−1)).
```
For example subtract the exponential; a positive interior maximum of the difference would contradict its differential inequality, with zero boundary values at R+1 and infinity. Since (x²−E) times this exponential is O(R), the same estimate holds past R+1. The case n=0 follows directly from the Gaussian.

Finally N_(d−2)/N_d=2/√(d(d−1)), so the resulting upper bound is O(d^(−1/4)N_d), exactly the order in the lower bound. Stirling then gives the stated two-sided bounded factor. The gain comes from sacrificing two degrees to damp the turning points, not from improving the bare Hermite sup norm.
