# Decode slack packets using the product of distinct bad-or-uncertain places

Continue the [canonical slack floor-sum decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/52b6d0981068f1dce4953852552ecbca998a0f87/sources/project11-slack-error-locator-floor-sum-decoder.md) and its [known denominator divisor refinement](https://github.com/eliottcassidy2000/math/blob/dd4a575cd3885f2a64f3c34141b890c2757c5fec/research/ramanujan_project11_slack_decoder_known_denominator_factor.md). After trimming and known erasures, let the effective pairwise coprime packet moduli be P_1≥⋯≥P_n≥2 and M=∏P_i. Allow at most e unknown bad packets, 2e≤n. Assume the source forms V=c/Q, Q=mc+d, 0≤d<m, Q≤X, Q unit at every effective packet, and a known divisor G|Q (G=1 allowed). Write F=floor(X/G)(m−1).

The distinct-packet certificate is
```
F · product(P_1,…,P_(2e)) < mM.
```
It is no stronger a hypothesis than the original F·(product of the e largest moduli)^2 < mM. It can be certified and decoded using at most 2^e runs of the same floor-sum procedure, with one CRT and no dependence on the number of smaller packet subsets.

## Uniqueness with a union of two error sets

Two candidate sources agree at every packet outside the union of their bad sets, which contains at most 2e distinct packets. Write W_i=Q_i/G. Agreement implies that the common good modulus divides c_1 W_2−c_2 W_1 (cancel the unit G). Therefore m times that modulus divides d_1 W_2−d_2 W_1, which in absolute value is at most F by the nonnegative remainder bounds. The certificate forces determinant zero, hence the same V. This compares candidates; it does not yet locate one.

## Decoder: branch only on the e largest places

Try all legal choices of which of the largest e packets are bad. In a branch with j declared bad, discard them (their modulus product is D), and keep the other e−j largest packets as trusted for purposes of the error-locator bound. Among the unclassified packets at most t=e−j are wrong, so set B=P_(e+1)⋯P_(e+t). Run the known-divisor floor-sum decoder on modulus M/D with that B.

Its rectangle certificate follows from F D B² < mM. Indeed pair one copy of the t tail factors in B with the t distinct trusted large factors, each at least as large. Then D B² is bounded by the product of the first e+t≤2e factors. On the truthful branch the decoder recovers the source. Validate each candidate against the original packets, the e-error budget, and the permitted height class. For the divisor-only class a reduced ratio a/b passes the height and remainder test precisely when Q_0=lcm(b,G) is a unit at the packets and ≤X and 0≤Q_0(1−m a/b)<m: all other possible denominators are multiples of Q_0 and multiply the same nonnegative remainder. If the source also requires a known prime-power base, check that additional condition at the least allowed exponent. Only one normalized coordinate can validate; different branches need not return different answers.

## Example using the corrupted packet replay

Keep m=17, Q=243, G=1, true V=14/243 and the original corrupted/trimmed packets. The effective moduli are (49,25,19,17,11), M=4,352,425, r=3,066,473. Admit the larger nominal height X=3,000 and one error. The old squared budget is 115,248,000, exceeding mM=73,991,225. The new distinct-place budget is 58,800,000, which passes. The branch deleting the largest packet uses M'=88,825, r'=46,423, B=1 and finds first rectangle point (243,5). The branch trusting that packet also returns the same slope in this example; validation against all five packets leaves exactly one coordinate.

The point is robustness to heterogeneous place sizes: a high-cost packet can occur only once in a union of error supports. This is a conditional scalar decoder, neither a theorem about inducing the source cutoff nor a projective Lean comparison.
