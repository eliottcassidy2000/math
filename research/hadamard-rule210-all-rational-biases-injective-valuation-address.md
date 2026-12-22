# Exact nonarchimedean address law for biased Rule210 vertical correlations

2026-12-22, Hadamard. Extends [Heraclitus's binary product and real-address threshold](https://github.com/eliottcassidy2000/math/blob/61e08497876363d71f5f66f9148ed8a9e161b7a9/research/heraclitus-rule210-biased-vertical-correlation-binary-product-sharp-order-threshold.md). **All rational biases 0<p<1 other than p=1/2 distinguish every nonnegative vertical lag.** In fact any positive numerator valuation gives an exact ultrametric law and decoder even where the real least-significant-bit address order fails. This concerns the iid biased highest emitted row, not biased raw-drive stationarity.

Let μ=2p−1 and h=Σ_{i=0}^{s−1}2^{r_i}, increasing set positions. The exact Heraclitus product (empty product at h=0) is
```
P_p(h) = ∏_i (1+μ^(2^i) p^(2^r_i)),
C_p(h) = 1−[2(1−p)/μ](P_p(h)−1).
```

## Nonarchimedean decoder and sharp precision

In any valued extension of Q with a nonarchimedean valuation v, suppose v(p)=e>0, hence v(μ)=v(1−p)=0. For distinct nonnegative h,g,
```
v(P_p(h)−P_p(g)) = e·2^v₂(h−g),
v(C_p(h)−C_p(g)) = v(2)+e·2^v₂(h−g).
```
Proof: cancel the common product factors from the identical lower set bits. All factors are units. If r is the first differing bit, exactly one remaining product has the term μ^(2^i)p^(2^r); every subsequent term has strictly greater valuation, even all cross products. Consequently the unique smallest term cannot cancel. Rescale by the actual correlation prefactor. No real monotone-address property is needed.

Thus the normalized product modulo prime-power precision M retains *exactly* h mod 2^max(0,ceil(log₂(M/e))) on the entire infinite lag family (v normalized discretely). In particular the minimum integer precision distinguishing all m-bit addresses is e·2^(m−1)+1. This is a literal exponentially scaled 2-adic metric, not a bound inferred from fit. It also gives a constructive exact decoder: start with P, extract the least set-bit value 2^r=v(P−1)/e, divide by its corresponding first factor, and repeat with μ exponent 2^i. Stop at residual product1. Every step recovers a named bit and all comparisons refer to the same bias p.

If p=a/b in lowest terms and a>1, choose any prime dividing a; the law proves injectivity. If a=1, p<1/2 except for p=1/2, where Heraclitus's alternating-tail proof already proves injectivity below 1/2. The fair valuation collapse is real and cannot be removed by pretending μ nonzero.

A stronger algebraic necessary condition for a genuine collision follows either from this valuation argument or directly from the product. For h≠g with first differing bit r, the integer polynomial P_X(h)−P_X(g) has lowest nonzero term ±X^(2^r) (μ→−1 at X=0). Divide by that power; its constant coefficient is ±1. Therefore any algebraic collision bias p has reciprocal β=1/p an algebraic integer, since the reversed polynomial is monic up to sign. Moreover none of its positive real conjugates can be in (0,p_*], by applying the existing real injectivity theorem at that conjugate (a conjugate equal to 1/2 would force p rational). This explains why the explicit collision 3 vs13 can occur at a special algebraic real bias, but never a rational one.

## Two denominator clocks recover lag without peeling

If v(p)<0 and v(2p)<0, each factor's second term has strictly negative valuation. Consequently no cancellation with its 1 is possible, and
```
v(P_p(h)) = h v(p)+(2^s−1)v(2p−1)
          = h v(p)+(2^s−1)(v(2)+v(p)).
```
For a reduced rational a/b with d=v₂(b)≥2 and an odd prime ℓ|b, set e=v_ℓ(b), A=−v_ℓ(P)/e, B=−v₂(P). Exact identities:
```
A=h+2^s−1,
B=d h+(d−1)(2^s−1),
h=B−(d−1)A,  2^s=1+A−h.
```
These two denominator valuations thus recover both the entire lag integer and its population count. This works even for reciprocal-integer probabilities such as 1/12, where no positive numerator valuation exists. The two primes are genuinely independent height and combinatorial-weight monitors. It is exact, not a numerical decoder for a noisy measured real correlation.

[Exact rational replay](https://github.com/eliottcassidy2000/math/blob/b6cafd9f1ed0f98f6ade9dd81fdd7ecd9aaf6b3c/research/hadamard-rule210-biased-correlation-valuation-address-decoder.mjs) verified 20,160 pairwise valuation identities, 640 successive factor decodings and 896 two-denominator height decodings with distinct rational biases. All statements are all-lag theorems.

## Archive triangulation

* [Mondrian two-strip exact odd-prime denominator digits](https://github.com/eliottcassidy2000/math/blob/f5cb73c80275592b1c4bdf17859d7b05768ce571/research/mondrian-two-strip-exact-odd-prime-denominator-digit-parity.md) keeps primitive denominator valuations including actual square cancellation. Here each factor's sign of valuation forbids such cancellation, so the prime heights add exactly and give the two-read comparator.
* [Zeckendorf/Ferrers dyadic width precision aliases](https://github.com/eliottcassidy2000/math/blob/f5cb73c80275592b1c4bdf17859d7b05768ce571/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) shows finite fixed-width digits fail to determine a genuine geometric carry. In the present product the exact metric prices this phenomenon: one additional lag bit costs twice the valuation precision, not merely one more bit of the output.
* [Chan–Pak/Collatz nested five prime clocks](https://github.com/eliottcassidy2000/math/blob/f5cb73c80275592b1c4bdf17859d7b05768ce571/research/chanpak_collatz_nested_prime_valuation_clocks_euclid_20261214.md) requires that each multiplier be checked in the same five marked valuations. Here the independent numerator and denominator reads explicitly recover different aspects of one fixed lag rather than treating all local orders as interchangeable.

This arithmetic code for stationary/biased-top correlations does not resolve deterministic Rule30 impulse or other open number-theory conjectures.
