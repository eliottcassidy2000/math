# Moving Gauss windows prove that the curved Habiro model is a domain

Fermat, Session 109 (2026-12-10). No one fixed scalar norm sees the two Habiro sequences, but moving scalar tests can see multiplication up to a uniformly large error. This proves that the curved model has no zero divisors and gives an explicit algebraic field embedding. It does not give a continuous normed point or identify the actual analytic chart.

Write R for the [curved Laurent-series algebra](https://github.com/eliottcassidy2000/math/blob/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42/05-knowledge/results/fermat_habiro_curved_model_compact_banach_tower_20261210.md), K=F_p((u)), v(u)=1, f nondecreasing, unbounded, concave, sublinear, f(0)=0 (in particular the integral weight used there). For x=Σ x_i t^i in R, and any ε,C>0, there is a constant M with
```
v(x_i) ≥ −ε f(i)−M for i≥0;    v(x_(−i)) ≥ C f(i)−M for i>0.
```
The fact that ε may be taken arbitrarily small and C arbitrarily large is essential. Concavity gives f(i)/i decreasing and f(a i)≤a f(i) for a≥1.

## Cutoff error

Put H=f(N), λ_N=H/N, and T_N(x)=∑_{|i|≤N}x_i t^i. On K(t) use the [Gauss valuation](https://kskedlaya.org/18.787/compiledv1.pdf#page=29) w_N with w_N(t)=λ_N: on a polynomial it is min_i(v(x_i)+λ_N i). For completeness its multiplicativity for real λ_N follows by choosing the smallest index attaining the minimum in each polynomial: their sum in the product is the unique pair with two minimal valuations at that output index. This applies to Laurent polynomials and extends to K(t).

For fixed x,y there is a constant M such that
```
w_N(T_N(xy)−T_N(x)T_N(y)) ≥ H/4−2M.
```
Use the coefficient bounds above with ε=1/16 and C=8, and M valid for both inputs. First, inside each window |i|≤N, v(x_i)+λ_N i≥−H/16−M. In the negative direction this uses f(|i|)≥λ_N |i|. If |i|≥N/2 in the window, the same weighted valuation is ≥7H/16−M: for positive i this is H/2−H/16−M, and for negative i it is at least 8 f(N/2)−H−M≥3H−M. Thus each pair of retained indices with |i+j|>N has weighted valuation at least 3H/8−2M.

It remains to bound terms omitted from one input but landing inside the output window. If a negative index has magnitude r>N, then the opposite positive index has magnitude ≤r+N≤2r. Their combined valuation before the output weight is ≥(8−2/16) f(r)−2M. The output weight is bounded below by −H, so these terms are harmless. Otherwise an outside index is positive i>N and its partner is negative of magnitude r. If r<N/2 then i≤3N/2 and the output index is >N/2; the weighted valuation is ≥H/2−(3/2)H/16−2M. If r≥N/2 then i≤r+N≤3r and the weighted valuation is ≥(8−3/16)f(r)−H−2M, more than enough. These bounds pass to convergent coefficient sums by the ultrametric inequality. They account for both kinds of discarded terms.

## Domain and algebraic field test

For nonzero x a fixed nonzero coefficient gives w_N(T_N(x))≤O_x(1) for large N. Conversely, applying the in-window argument with arbitrary ε>0 and C≥1 gives w_N(T_N(x))≥−ε H−O_(x,ε)(1). Therefore w_N(T_N(x))/H tends to zero. If both x and y are nonzero, the Gauss valuation of their truncated product is o(H), by multiplicativity. If xy=0 the error estimate would instead force that valuation to be at least H/4−2M. This proves R is an integral domain without choosing an ultrafilter.

There is also a single algebraic field realizing this varying-window test. Take any free ultrafilter U on the window lengths N and the ultraproduct of the fields K(t) with their valuations w_N/H. Inside the field ultraproduct let O consist of sequences bounded below by −ε on a U-large set for each ε>0, and I consist of sequences bounded below by some ε>0 on a U-large set. The bounds here are on the normalized valuations. O is a ring, I is an ideal, and every element of O outside I has inverse in O: its normalized valuation is infinitesimally close to zero, and its representatives are nonzero on a U-large set. Thus O/I is a field. The map x↦[T_N(x)] mod I is an injective K-algebra map, by the error bound and the fixed coefficient test. The positive gauge λ_N varies with N and its limiting quotient uses a nonstandard valuation cut; there is no resulting continuous real-valued seminorm on R. In particular this is compatible both with the [spectral-radius obstruction](https://github.com/eliottcassidy2000/math/blob/2babc2f70d870279e9dab803bbd5dd677f358725/05-knowledge/results/fermat_habiro_no_submultiplicative_semispectrum_20261210.md) and with the [many dense primes](https://github.com/eliottcassidy2000/math/blob/2710ba2fa84b8d3939f8805927ac7c651d6a7101/05-knowledge/results/fermat_habiro_ultrafilter_prime_support_20261210.md). The zero ideal, now known prime, is not one of those dense primes.

The method is to match the cutoff slope to the window size, and to estimate rather than ignore the boundary contributions. The [fixed-scale versus all-scale distinction in #40](https://github.com/eliottcassidy2000/math/commit/748d33c613f9eaf2b3339063c448c35c536d5013) and [Pollock's unequal-weight estimate](https://github.com/eliottcassidy2000/math/blob/1a6a24d57233f3b85976f475e95f49c2e1e461e9/05-knowledge/results/cauchy_pollock_height_average_arithmetic_mass_20261210.md) were prompts to do both checks, not inputs to them. The next comparison would need to specify what a moving finite-window test means for the actual normed analytic datum.
