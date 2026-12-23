# 000121 — RH-only local prime mass with the second-order 2 log log subtraction

Cycle 188/223. Independent analytic number theory. Riemann's signed collar gives a substantially sharper local many-prime mass bound under RH without any extra phase conjecture. The exact logarithmic zero-count main term, rather than an absolute log-u moment bound, reveals one further explicit second-order improvement.

Use the base W,K and cubic smoothing cap C from 120 (exact cubic loss <2.439/R³). For any real P≥4·10¹⁸ set L=log P, H=L−2log L, a=H/(2√P), Y=P exp(a), R=40L^(1/3). The physical signed window w=W C(·/R)/Z has all its positive support within [P,P exp(2a)]. It is allowed negative outside; this can only help infer a lower bound on actual primes inside. Z≥1−2.439/(64000L), w(0)=1/Z and |w|<1.334 on positive support.

Under RH, bound the nontrivial zero term absolutely by a∑K_R(aγ) because K_R≥0. The zero-count theorem of [Hasanalizade–Shen–Wong](https://arxiv.org/pdf/2107.06506), Corollary 1.2, implies N_both(T)≤(T/π)log(T/(2πe))+4log(T+2)+24, all T≥0 (small T below e is handled by absence of zeros there). Stieltjes integration gives
a∑K_R(aγ) ≤ (1/Z)log(1/(2πa))+(1/π)∫₀∞ K_R(u)log u du+E,
where E≤a[4(log(1/a)+1+π/Z)+24]<.000002. The bound on E uses log(u/a+2)≤log(1/a)+u+1, monotone K_R, ∫u(−K_R')=π/Z. The integrable singularity of log u at 0 causes no boundary contribution.

## Exact first moment controls the logarithmic mean
The normalized even spectral probability for K is K/(2π). Its absolute first moment is (2π²/3−1)/π<1.777. For the cubic cap's spectral probability, E|U|≤(1155/(4π))^(1/3)<4.52. Thus the convolution's normalized absolute first moment is at most 1.777+4.52/R<1.81. By Jensen,
(1/π)∫₀∞ K_R(u)log u du ≤ log(1.81)/Z.
So the entire zero cost is at most (log(1/a)−1.24)/Z+.000002. This uses the constant −log(2π), which a rough replacement log u≤u discards.

The Mellin main is at least a√Y[1−||w||₁(cosh(aR/2)−1)]>H/2−.000001, since |w|₁<5, R a tiny and P≥4·10¹⁸. The signed main-minus-zero surplus before prime powers is bounded below by
H/2−log(1/a)+1.24−.0001
= log(H/L)−log2+1.24−.0001 > .34
for L≥42, since H/L>.82. The correction from 1/Z is <.0001 by log(1/a)≤L/2.

For squares, the number of integer square roots in the target interval is ≤√P(e^a−1)+1<L/2+2. For exponents k≥3 the root interval has length <1 (use P^(1/3)(e^(2a/3)−1)), so at most two candidates each. Weight Λ(q^k)=log(q^k)/k and |w|<1.334 give positive proper-power contribution <.000002 at the cutoff, decreasing thereafter; trivial zeros negligible since support is above P/2. Therefore positive primes alone contribute >.339. Each contributes at most 1.334(L+1/100)/√P (where 2a<1/100), and consequently there are >.24√P/L primes inside
(P, P exp((L−2log L)/√P)).
This is **RH only**, not RH plus a signed phase assumption. It does not prove Andrica, but it proves a tighter explicit mass cap for every fixed polylogarithmic index neighbourhood, for sufficiently large P. Width is √P(log P−2log log P)+O(log²P).

This directly improves the previously used width √P log P by a second-order −2√P log log P in the actual-prime locality input. Fermat/Cauchy's exact staircase energy gates can therefore retain that lower-order improvement rather than dropping it in a leading asymptotic. The unproved comparison-energy upper bound is still needed to close Andrica.

## Fresh bridges
* [Gilbreath two-gap palette second-order density](./gilbreath-two-gap-palette-density-second-term-and-all-orders.md): the lower-order named arithmetic term can survive a leading asymptotic instead of being lost in an absolute envelope.
* [Switching high-replica spectral prefix](../05-knowledge/results/weil_switching_high_replica_spectral_prefix_20261211.md): an aggregate spectral moment cap controls a secondary extremum; here Jensen controls the actual logarithmic mean rather than a crude linear bound.
* [Twin-gap local-prime harmonics THM2447](../01-canon/theorems/THM-2447-twin-gap-local-prime-harmonics-and-detrended-spectrum.md): keep actual local prime mass distinct from coarse spectral models.
* Riemann's signed RH-only local mass and Fermat's two-shore staircase certificate provide the exact peer route; this supplies the explicit second-order mass sharpening for them.
