# Arbitrarily many bridge ports can be boosted together

The [two-port synchronized family](https://github.com/eliottcassidy2000/math/blob/f3734e54f861117791423861a91f87e2888d1065/research/gauss-gilbreath-synchronized-two-port-boost-bounded-interaction.md) has both add-one singular-series ratios unbounded but bounded interaction. There is such a family with **any number k of optional bridge sites**. All k marginal boosts tend to infinity along the same sequence. If R(S) is the singular-series ratio for adding the ports in S to the mandatory sites, then uniformly for every exponent
```
(k! / k^k) · product_i R({i})  ≤  R(all ports)  ≤  product_i R({i}).
```
Moreover each connected log interaction of order r≥2 is nonpositive and its prime tail beyond P is uniformly O(P^(1−r)), with the bank size and r fixed.

## A synchronized packet at arbitrary rank

Use the two five-gap windows from the two-port source: half-gap rows `(1,2,q+6,6,8)` and `(1,2,6,q+6,8)`, with q=2^s. Their endpoint and valuation controls and their positive first drops at depths three and four are unchanged. In half-offset coordinates, retain mandatory sites 0,…,k−1 before the first window, start that window at k, and give the bridge length `g=2^h−22`, where `2^h>k+23` and h≥5. The bridge endpoints are `q+k+23` and `q+k+2^h+1`. Put the k optional sites at `q+2^h+i` for 0≤i<k. They are all strictly inside the bridge. There are m=k+12 mandatory sites. Multiply every half-offset by the odd primorial through m+k and double to obtain ordinary prime offsets. At primes ≤m+k all sites already coincide; at larger primes they cannot fill the residue space. The entire packet, including all ports, is admissible.

Use [Cauchy's positive-density prime class](https://github.com/eliottcassidy2000/math/blob/0745aa2a872758f534d4da12be9681e4ae4c4a7a/research/gilbreath-optional-bridge-unbounded-singular-series-boost.md) with ord_p(2)=8b_p, b_p odd, after omitting the finite scaling primes. For any finite packet of these primes choose odd L divisible by every b_p, and take s=h+4L. Then q+2^h=0 modulo every selected prime. The i-th optional site collides with the i-th mandatory prefix site **at exactly the same chosen primes for all i**. At those primes its marginal factor is (1−1/p)⁻¹. Elsewhere above m+k, the marginal factor is bounded below by `1−m/((p−1)(p−m))`; these losses have a convergent product bounded away from zero. Since the selected prime class has divergent reciprocal sum, letting the packet grow drives all k marginal ratios to infinity together. This uses only exact local factors, not a prime-tuple prediction.

## Joint and higher connected factors

At a prime above m+k the ports are pairwise distinct. Write a=p−ν_p(B) for the number of phases allowed by the mandatory set B, and let j be the number of active ports (those not already blocked). The factor in the all-port ratio divided by the marginal product is `(1−j/a)/(1−1/a)^j`. It is at most one, decreasing as j grows, and increasing with a (differentiate its logarithm). Thus it is bounded below by the same expression at j=k,a=p−m. All small primes contribute exactly one to the interaction. Multiplying the weaker factors over all integers n=p−m≥k+1 gives
```
product_(n≥k+1) (1−k/n)/(1−1/n)^k = k!/k^k,
```
by telescoping factorials. This proves the global bound.

For a set S of r≥2 ports, define its connected log interaction as
```
I(S) = sum_(T subset S) (−1)^(r−|T|) log R(T).
```
Local terms vanish if any port is inactive. Otherwise the term is the order-r forward difference of log(1−x/a) at zero; the linear normalization of each site has canceled. Repeated integration of the derivative gives the exact expression
```
I_p(S) = −(r−1)! integral_[0,1]^r (a−t_1−…−t_r)^(-r) dt.
```
Thus the sign is nonpositive, and for p>2(m+k) its magnitude is O(p^−r). Summing even over all integers gives the promised tail, a stronger uniformity at each additional interaction order. All these interaction maps extend continuously in the profinite exponent, because finite heads are periodic and tails uniform. Individual ratios still need not converge uniformly. Their divergence does not conceal a divergent genuine interaction.

This uses the [negative association of distinct veto sites](https://github.com/eliottcassidy2000/math/blob/256b40bf4623d7e11b61ddb4ae7e8581eda41aad/research/gilbreath-bridge-wheel-negative-association-orbits.md), the [affine-palette shared phase](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b3fb8666c0a2a81153f8288af02222553a453886/sources/project03-arbitrary-closed-projective-limit-palettes.md), and the [joint-shadow account](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) as distinct operations: identify the common residue before conditioning, then subtract every proper joint contribution. These statements concern singular-series ratios of a fixed number of named sites, not occurrence or a leading-column estimate.
