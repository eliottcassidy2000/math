# A fourfold energy test for the balanced-root Chowla input

This takes [the balanced-root reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) as a conditional premise and uses the persistence idea from the [twin-deficit octave test](hardy-littlewood-triangle-deficit-octave-persistence-and-siegel-windows.md). It proves an equivalence for the auxiliary distribution hypothesis, not that hypothesis.

Fix θ<1 and κ>0 as in the balanced-root criterion. Let Q=floor(X^θ), M_q=X/q, let R_q be the number of eligible residues at odd q≤Q, and let
```
S(q,r;t) = Σ_(X<n≤t, n odd, n≡r mod q) λ(n)λ(n+2).
H_q = max_(eligible r, X≤t≤2X) |S(q,r;t)|.
A = Σ_q H_q.
E = Σ_q Σ_(eligible r) (1/M_q) ∫_X^(2X) |S(q,r;t)|² dt/X.
```
Empty rows contribute zero. The maximal hypothesis A≪_J X/log^J X for every J is **equivalent** to E≪_J X/log^J X for every J. Quantitatively,
```
A ≪ Q + E^(1/3) (X log(2Q))^(2/3),
E ≪ A^(1/2) X^(1/2) log²(2Q).
```
For the first bound, on a row achieving H_q≥4, a displacement of at most qH_q/4 changes the prefix sum by at most H_q/4+1. At least one such one-sided interval is inside the octave (for large X, H_q≤M_q+1). The row contributes ≳ H_q³/M_q² to E. Hölder and Σ_q M_q≪X log(2Q) give the bound; the small peaks cost O(Q). This persistence works for either sign, since the selected row has bounded increments in both directions. For the reverse, E≤Σ_q R_q H_q²/M_q≪Σ_q R_qH_q. By Cauchy–Schwarz this is at most a constant times (A Σ_q R_q² M_q)^(1/2). Odd polynomial roots satisfy R_q≤2^ω(q), so R_q²≤d₄(q), and Σ_{q≤Q} d₄(q)/q ≤ (1+log Q)^4 by expansion into four factors. Since θ<1, Q is negligible at every fixed log saving.

## Remove the maximum, the integral, and the diagonal

Write c(n)=λ(n)λ(n+2). The following weighted fourfold correlation is an equivalent cancellation target:
```
Σ_(odd q≤Q) (2q/X)
  Σ_(h>0, 2q|h)
  Σ_(X<n≤2X−h, n odd, n mod q eligible)
       (2X−n−h)/X · λ(n)λ(n+2)λ(n+h)λ(n+h+2).
```
Indeed expanding the square and integrating pairs of prefixes gives weight (2X−max(n,m))/X. The common eligible residue is automatic at m=n+h, and both n and m are odd exactly when the lag is even. The diagonal is nonnegative and O(Σ_q R_q)=O(Q log(2Q)), using 2^ω(q)≤τ(q) and the elementary divisor sum. This is negligible. In particular one does not need termwise four-point cancellation at each h or modulus: signed pooling with this specific triangular weight is enough. Conversely an arbitrary unmarked average over lags is not this criterion: if q does not divide h (and h is not even), that pair cannot contribute.

If θ>37/38, the preceding balanced-root result then gives Hardy–Littlewood under Dirichlet GRH and this fourfold estimate. Ordinary unmarked Chowla for fixed distinct shifts is not being invoked as a proof: the shifts and moduli here grow with X and the roots remain named. At h=2 the middle λ factors cancel exactly, leaving λ(n)λ(n+4); that is only the q=1 row and costs O(1) under this normalization even with no cancellation. This distinguishes the actual weighted fourfold target from a blanket demand for four distinct offsets.
