# Exact endpoint-zero cooling clock, including the hidden interval

[Marked sample geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/4d6ecb182da821640357154b4f9009899f5ae647/abstract-concepts/gilbreath-probe-geometry-log-versus-linear-zero-clock.md) sends the selected marks to zero. Requiring a bound on *every* intervening height gives a separate sharp clock.

Let L>0 and H>0. A t-fold word of nonnegative absolute-difference drivers sends both endpoints of [a,a+L] to zero and its whole interval into [0,H] iff
```
L ≤ (2^t−2) H.
```
This holds for real data a≥0. It also holds with integer a,H,L and integer drivers when L is even, and it still holds when the cap is demanded only at every integer height of that interval.

**Lower bound.** Immediately before the last fold about c, the whole output lies in [c−H,c+H], and the two endpoint values equal c. The preceding t−1 folds produce a continuous piecewise affine map with slopes ±1 and at most 2^(t−1) monotone segments. Each interior segment has variation at most 2H, and the first and last have variation at most H each. The total variation is exactly L, yielding the bound. If only one endpoint is required to vanish, the same argument gives (2^t−1)H. Integer drivers have only integer breakpoints, inductively because the affine pieces have integer intercepts and slopes ±1. Hence a cap tested on every integer input already bounds the full real interval.

**Construction with one marked endpoint.** For s folds, choose the descending dyadic drivers (2^(s−1)H, …, 2H,H). They send [0,(2^s−1)H] into [0,H], taking its upper endpoint to zero: that endpoint runs through (2^(s−1)−1)H, …, H,0. For a shorter interval [0,M], choose the smallest s with M≤(2^s−1)H. Restrict the full interval to its rightmost M units and translate back. Only the first driver changes, to M−(2^(s−1)−1)H, which is nonnegative by minimality. Pad with identity folds about zero if more folds were permitted. The same construction remains integral.

**Both endpoints.** Fold first about a+L/2. Both endpoints now agree at L/2, the top of the new interval. Use the one-endpoint construction with M=L/2; its criterion is L/2≤(2^(t−1)−1)H. In particular the integer window [0,40] can be kept under cap 2 while taking both endpoints to zero in five folds, not four. An explicit word is (20,6,8,4,2). The first 20 creates [0,20] and the last four letters preserve the marked endpoint while reaching cap 2.

This is a uniform abstract fold bound, not an arithmetic supply of drivers. Archive cross-reads: [dyadic Smith towers of interval triangle flux](https://github.com/eliottcassidy2000/math/commit/5c16844e8dfbd541e0af2b78175ab8fa3c3aef77) for the scale doubling; [distinct-slot Hall condition](https://github.com/eliottcassidy2000/math/commit/86fcffe4ec3b77aed8ef454a5e58f1eea94a0d16) for charging the end pieces separately; [the Petersen Picard curve](https://github.com/eliottcassidy2000/math/commit/780f69f33e86defc25c83a2eaec44fc09a1a0e67) for keeping integrality separate from a real construction.