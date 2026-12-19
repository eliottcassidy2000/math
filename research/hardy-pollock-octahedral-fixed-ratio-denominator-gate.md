# The denominator determines the dyadic gate for an octahedral fixed ratio

Combine [Nemenyi's fixed-ratio sieve](https://github.com/eliottcassidy2000/math/blob/77be5c79f220c637fa2f306492197f2c3707a36c/research/nemenyi-pollock-octahedral-fixed-ratio-sieve-and-dyadic-freeze.md) with the [FCC split count](https://github.com/eliottcassidy2000/math/blob/1ba9f7903634afc7f13d5c7182ef5af95a9e582a/research/hardy-pollock-pinned-cubes-ternary-register-no-vieta.md#the-octahedral-counterpart-freezes-at-2-rather-than-3). Consider the seven-slot chart with reserved indices m−1,m,m+1, quartet mean m, target 5m³, and FCC coordinates A,B,C. Write C/m=a/b in lowest terms, b>0. We require b|m for the integrality of C. The equation is
```
m(A²+B²+C²)+ABC = m(m²−19)/6.
```
The chart has 4|m. Put s=v₂(m)≥2 and h=v₂(b). The exact **dyadic** compatibility table is:

* h=0: impossible.
* h=1: every s≥2 is allowed.
* h=2: only s=2 is allowed.
* h≥3: every s≥h is allowed.

To prove it, v₂(ABC)=s−1 forces even b and v₂(C)=s−h. Thus v₂(A)+v₂(B)=h−1. If s=h then C is odd; A,B must have opposite parity, so choose valuations (0,h−1). If s>h then C is even; A,B must have the same parity, so their valuations are either both zero (h=1) or both positive (h≥3). Conversely fix C at the required value and choose A with the chosen valuation α. View the displayed equation as a quadratic in B and divide by 2^(s−h+α). Its linear coefficient is now odd, its quadratic coefficient even. Reduction is a bijection mod 2 and the odd derivative lifts uniquely. The right-hand side after subtracting the fixed terms has exact valuation h−1−α, so the root B has that valuation. This proves sufficiency at 2, not across other places or under positivity. Replay: 112,320 triples across centers m in {1,3,5}·2^s with s=2,…,5, checking every C modulo 2^s.

## What happens to the stronger sieve exponent?

The fixed-ratio sieve requires B₀=b²−6a²>0. Its formal stronger case would have 19B₀ a square, equivalently b²−6a²=19c² for some integer c. But every nonempty ratio has b even and a odd. The left side is then 2 or 6 modulo 8, while 19c² is 0, 3 or 4. Thus the stronger character-degenerate case is not present among any admissible ratios. In particular the tempting ratio 1/5 has B₀=19 but is ruled out at 2 at every center. Every ratio that could actually work in this pinned chart is in Nemenyi's two-distinct-character branch; this does not rule out further savings from a different method.

For the explicit m=12K Pell orbit with K even, s≥3. No ratio with denominator exactly divisible by 4 can occur on that orbit at any step, even though such denominators are not universally excluded in the full chart. The ratio 1/6 lies in the h=1 branch; the blocking prime 17 remains a genuine odd-prime restriction independent of this compatibility check. The remaining goal is to control a ratio bank that grows with the root, or move the anchors. Neither the dyadic table nor the fixed-ratio sieve proves the seven-term conjecture.
