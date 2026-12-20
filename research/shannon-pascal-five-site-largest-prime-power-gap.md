# A largest prime-power gap, even in fixed-prime smooth bases

For every odd base q, let P be its largest prime-power factor (P=p^r exactly dividing q). In the non-reflected shortest five-site tie of the [five-site capacity problem](https://github.com/eliottcassidy2000/math/blob/c8021dac8a59eab19b83ed69f2b6be10ce9c752b/research/pascal-five-site-composite-sharp-capacity-threshold.md), there are absolute positive constants c,C such that

    Δ+C ≥ c √P / q^(1/4),    Δ=4h/3−s,  h=(q−1)/2.

In particular a pure prime-power base, even q=3^r with fixed prime, has Δ+O(1) ≳ q^(1/4). More generally P≥q^(1/2+ε) gives a q^(ε/2) lower bound. The [largest-prime bound](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md) is better when the primary factor is just a prime; take the maximum of the two.

## The valuation loss is O(Δ+1), not O((Δ+1)³)

Argue by contradiction along a sequence with M=1+|Δ|=o(√P/q^(1/4)); the known O(1) opposite-side bound lets us use |Δ| here. Then P→∞, M=o(q^(1/4)), and M=o(P). The [endpoint offset bound](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) gives M ≳ P^(1/4), ruling out both endpoints. For the central profile use the established [quantized trace register](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md):
```
R=q−2d, T=6b−q,  3T−R=H∈{14,16,…,28}
W=18(a+e)−12q=H−8R−36.
```
The three marked integers are nonzero and O(M). Each pair has a bounded nonzero integral combination: 3T−R=H, W+8R=H−36, and W+24T=9H−36. Thus no two valuations exceed floor(log_p 216). The product of the three p-primary parts is at most 216² max(|R|,|T|,|W|)=O(M). This argument works at the small fixed primes too.

For sufficiently large q on the putative sequence the offsets have absolute value less than P. The identities defining them give v_p(d)≤v_p(R), v_p(b)≤v_p(T), and v_p(a+e)≤v_p(W), even at p=3 (the added multiples of q have valuation ≥r; the other integer coefficient only increases its term's valuation). The exact trace modulo q gives P | abde. Also min(v_p(a),v_p(e))≤v_p(a+e). Consequently the more divisible odd slot has p-primary part g≥P/(c₁M). We may cap g at P so that g divides q.

## The real side detects the remaining primary factor

For the tagged slot the normalized coordinate is 2j/B with B=q/g odd and B≤c₁ q M/P. The trace-profile estimate gives either f_H(2j/B) or 3f_H(4/3−2j/B) of size O(M²/q), where f_H(X)=3HX²−(4H+24)X+36. A nonzero value has magnitude ≥B⁻², and M² B²/q=O(q M⁴/P²)=o(1). So it would have to vanish. The seven irrational profiles cannot vanish on rational inputs; in the remaining H=28 profile the limiting branches force the exact root 1/3 or 1 in the tagged variable, neither possible as 2j/B for odd B. This contradiction proves the uniform assertion, without fixing r or the cofactor.

The key change from the fixed-cofactor valuation proof is to charge all three offsets jointly. Their pairwise linear identities keep two p-primary parts bounded, even where a single residue test cannot certify which slot spends the precision. This is an exact local arithmetic statement in the formal five-site model, not a relation between its optimal shapes and consecutive primes.
