# Binomial-centred eta comparisons are stable through log₂ X − (5/2+ε) log₂ log X

This sharpens [Euler’s unconditional typical-depth bound](https://github.com/eliottcassidy2000/math/blob/0ff74ddfe49b0fed1ada22cd6b3c1479b0fbf1f4/research/gilbreath-eta-logarithmic-depth-density-of-strict-failures.md) from a 7/2 to a **5/2** coefficient. For prime starts P in [X,2X] and 2≤d≤C log X, the fraction having any strict eta-square sign failure at folds at most d is
```
O_C(log X · d^(1/4) · 2^(d/2) / sqrt X).
```
In particular almost all prime starts have simultaneous strict preservation through d=floor(log₂ X−(5/2+ε)log₂ log X). No theorem on maximum gaps, tie preservation, or the fixed prime-2 wall is used. The first both-parent-strict example in the [finite census](https://github.com/eliottcassidy2000/math/blob/a1f0558ba5d08eaa7c04419e6ebafb97f91da092/research/gilbreath-eta-folds-eight-to-eleven-first-two-strict-parent-reversal.md) explains why one must control actual signed magnitudes, not just whether parents passed.

## Centre the linear comparison at the binomial midpoint

For fold t let p_0,…,p_t be the window, g_i=p_(i+1)−p_i and m=floor(t/2). Use common scale H=2p_m, not the endpoint sum. At the first row the absolute error in 24-scaled units, relative to H times the ordinary gap, is exactly
```
g_i |(p_i−p_m)+(p_(i+1)−p_m)|.
```
Iterating the ordinary absolute-value Lipschitz inequality and adding the two *aligned* parent envelopes, the signed comparison error is bounded by the sum over i of this quantity with weights w_i=binom(t−1,i). Thus binomial weight near m only pays for the distance to a nearby marked prime.

Put gaps into consecutive index shells about m: shell zero has |i−m|≤ceil(sqrt t)+1; shell j≥1 is up to ceil(2^j sqrt t)+1 excluding the previous shell, clipped to 0,…,t−1. Write B_j(P)=Σ_shell w_i g_i and let L_j(P) be the index-centred window span containing p_m and both ends of every gap in this shell. The comparison error is at most 2Σ_j B_j(P)L_j(P).

By the prime number theorem every window in the stated range lies below 3X for large X. Summing a fixed-index gap over prime starts counts any underlying gap at most once. Therefore
```
Σ_P B_j(P) ≤ 2X · Σ_shell binom(t−1,i).
Σ_P L_j(P) ≤ C X · 2^j sqrt t.
```
The second line amounts to counting each underlying gap at most the number of index positions in the centred interval. The binomial total in shell zero is at most 2^(t−1). For j≥1 it is at most C·2^t exp(−c 4^j): the centred binomial mgf is cosh(v/2)^(t−1)≤exp((t−1)v²/8); optimize Markov on both tails. Clipping can only help these estimates.

If the ordinary comparison is strict, its absolute size is at least 2, and H≥2X. Failure thus requires 2Σ_j B_j L_j≥4X. Sum its square-root indicator, then split shells and use Cauchy–Schwarz in P:
```
#bad at fold t
 ≤ C X^(−1/2) Σ_j Σ_P sqrt(B_j(P)L_j(P))
 ≤ C sqrt X · 2^(t/2)t^(1/4) Σ_j 2^(j/2)exp(−c′4^j)
 = O(sqrt X · 2^(t/2)t^(1/4)).
```
The geometric sum over all t≤d costs no extra d; dividing by the number of prime starts via the prime number theorem gives the stated bound. For the near-critical cutoff the bound is O((log X)^(−ε/2)). For fixed d it gives O_d(sqrt X) exceptions. This is an upper guarantee, not a matching lower threshold.

## Archive transfers and limit

The [shared Pascal bank](https://github.com/eliottcassidy2000/math/blob/a1f0558ba5d08eaa7c04419e6ebafb97f91da092/research/gilbreath-eta-folds-eight-to-eleven-first-two-strict-parent-reversal.md) aligns the two overlapping parents. The [triangular Young boundary and first crossing](https://github.com/eliottcassidy2000/math/commit/3b121497b61bbb7b23d0a1a1071c78e92b65519c) motivates measuring from one physical mark, not recentering the two parents independently. The [three-offset interval ledger](https://github.com/eliottcassidy2000/math/commit/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md) transfers the bounded-overlap argument for sums of windows. This proof allows long windows at particular starts and cannot be specialized to a conclusion about the prime-2 start.
