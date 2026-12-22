# Cubic marked carry lengths: an asymptotic upper constant of 180

The [integer cubic lift](https://github.com/eliottcassidy2000/math/blob/main/research/principia-critical-carry-integer-cubic-upper.md) preserves the bound 1500r³+25r+2 of [Kaczynski's real-tail construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md). A sharper asymptotic evaluation of its support test gives limsup L_min(r)/r³≤180, with no new integer rounding step.

Use notation b=17^r, D=17b+65, a=64/81, λ=ln(81/64), and keep the same integer ramp. Its length s satisfies limsup s/r≤τ=ln(17)/λ<12.1, from the ramp estimate s≤ceil(log_(81/64)(17b+1)). Its carries are nonnegative and at most b. Use the tail interval [s+1,s+1+M] with M=180r³ and its full integer grid I, then end at zero. For a polynomial p of degree <r put S=max|p| on this interval. Reproducing-kernel evaluation and the bounded variation of |p|, as in the real-tail proof, give
```
S <= (r²/M)(sum_{j in I}|p(j)|+2r S),
S <= sum_{j in I}|p(j)|/(178r).
```

The marked tail must realize the exterior signed geometric functional minus the fixed ramp. For sufficiently large r, s+1≤12.1r. Chebyshev extrapolation for the ramp, at distance ≤s+1 from the tail, gives |p(j)|≤S exp(2 sqrt(12.1/180)). Thus the contribution of its s+1 sites is at most b S·12.1r exp(2 sqrt(12.1/180)). The exterior geometric functional contributes O(b S): at −n use the extrapolation exponent bound
```
2r sqrt((s+1+n)/M)
 <= 2 sqrt(12.1/180) + 2 sqrt(n/(180r))
 <= 2 sqrt(12.1/180) + λ n/2 + 2/(180λr).
```
Multiplying by a^(n−1) and summing gives the uniform constant since a exp(λ/2)<1.

Consequently the support requirement for the tail, normalized by b sum_{j in I}|p(j)|, is at most
```
(12.1/178) exp(2 sqrt(12.1/180)) + O(1/r) < 0.115
```
for sufficiently large r. For example the leading expression is below (12.1/178) exp(0.519)<0.115. The decimal check can be replaced by exp(0.519)<1.681, obtained by summing through order five and bounding the subsequent terms by a geometric series. By convex separation a real tail with carries bounded by 0.115b exists. Its edges, including the zero joins, use at most 145·0.115b=16.675b, leaving at least 0.325b beyond the uniform cap 17b even before its additive 65.

The exact integral Hasse jet lets us round the quotient by (z−1)^r, as in the linked lift, moving each carry by at most 2^(r−1) with no length increase. The edge perturbation is o(b). The total length is therefore at most 180r³+O(r) for all sufficiently large r. This concerns the unrestricted signed carry model, not the pinned phase.

Archive leads: the [Ferrers diagram space](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/integer_decomposition_geometry_20261203/FERRERS.md) suggests charging exactly the occupied ramp rather than the whole address strip; the [Chan–Pak pentagon selectors](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_pentagon_run_factorial_20261208/README.md) suggest validating a joint selector rather than independent one-direction witnesses, here using support inequalities in every direction; and the [finite Artin descent sector](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gestalten_absolute_artin_shtuka_first_sector_20261208.md) motivates separating the real lift from the integral comparison on the marked jet. These are analogies for the proof steps, not claims of equivalence.
