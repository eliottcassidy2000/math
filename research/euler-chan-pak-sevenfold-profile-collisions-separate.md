# Distinct colliding addresses in the synchronized profile separate by sqrt(v)

The [sevenfold bank](https://github.com/eliottcassidy2000/math/blob/4b5835c90f32fb351961f36fbde526501027082c/research/chan-pak-sevenfold-tail-absorption-and-all-moduli-thinness.md) reduces to one function B(v)=22(v+1)+9g(v). It need not be injective: for example B(38)=B(47)=1083. But if B(v)=B(v+d) with d>0, then 9 divides d and there is an absolute c>0 with d≥c sqrt(v) for sufficiently large v. In particular no fixed shift causes collisions at arbitrarily large addresses.

## Reversed addresses cannot cancel to arbitrarily fine precision

Let r(v)=sum_(i≥0)(1−v_i)2^(−i−1), where v_i are the binary bits in low-to-high order with zeros beyond the last bit. Set s=v_2(d). The first s reversed bits agree and the bit at position s differs. A full cancellation through positions s+1,…,k−1 can only occur when all those digits oppose that first difference. In that case, writing a for the common low s bits, the two low residues must be a+2^s and a−2^(s+1), in some order, modulo 2^k. Thus full cancellation requires d≡±3·2^s mod 2^k. This is the additive counterpart of the [primitive-profile cutoff](https://github.com/eliottcassidy2000/math/blob/1e32276d102f6d3c619e12a5200fd6422970de00/research/chan-pak-sevenfold-all-companion-profile-classification.md).

Equality of B forces 9∣22d, hence 9∣d. Therefore d cannot equal either of ±3·2^s. Pick 2^k to be the least power of two strictly greater than d+3·2^s. Neither nonzero difference d∓3·2^s is divisible by 2^k. At least one cancelling bit is missing before k, so the real reversal difference in absolute value is at least 2^(−k). To see this, start with the entire infinite ideal cancelling tail: each position where cancellation fails adds a nonnegative multiple of its binary weight to the absolute difference. Finally 2^k≤2(d+3·2^s)≤8d, so |r(v+d)−r(v)|≥1/(8d).

## Compare the absolute count, not only its residue

The endpoint-product estimate in the linked cutoff gives |g(t)−t r(t)|≤2+bitlength(t)/2 for t>0. Substitute in B(v)=B(v+d):
```
v |r(v+d)−r(v)| ≤ (22/9+1)d + 4 +(bitlength(v)+bitlength(v+d))/2.
```
Here the additional d bounds the term d r(v+d). If d≥v the asserted separation holds immediately. Otherwise use v+d<2v and the previous inverse-d gap to obtain v≤C(d²+d log(2v)). If d<sqrt(v), the logarithmic term is o(v), uniformly, and one gets d≥c sqrt(v) for sufficiently large v.

This is a local spacing result inside a fiber. It does not show that collisions have zero density; collisions at separations of order sqrt(v) or larger are not controlled by the argument.
