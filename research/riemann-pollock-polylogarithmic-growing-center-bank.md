# A growing smooth-center bank still misses almost every forbidden shell

Strengthen [Littlewood's fixed-bank bound](https://github.com/eliottcassidy2000/math/blob/916763d1291601a7b76702cf367aaecfa8d9d65f/research/littlewood-pollock-fixed-center-bank-polylogarithmic.md) on the original deficit 24a−48. For either solid family, fix A>0. The number of starts a≤X with any repair in the 1:3 chart whose center b has all prime factors ≤(log X)^A is at most
`X^{max(0,1−1/A)+o(1)}`,
where the o(1) is **in the exponent**. In particular almost every start, also inside each fixed progression prescribing split depths, either has no repair or needs a center prime exceeding every prescribed fixed power of log X (with the quantifier understood one A at a time).

The argument counts a superset defined by the height and center congruence. The height screen gives a<b<2a. The target polynomials 3N_T and 3N_O are the squarefree cubics in the [center-jump note](https://github.com/eliottcassidy2000/math/blob/20ee52bf4edf972aaeb2ec9ef4c8684af5ded15d/research/pollock-ceiling-gap-center-jump.md). Necessarily b divides the relevant cubic at a. At every prime away from its fixed discriminant the cubic has at most three roots mod p^k. At a bad prime the root count is still bounded uniformly in k, by squarefreeness over Q_p (equivalently by the fixed resultant bound on simultaneous valuations of the cubic and its derivative and then Hensel separation). Thus by CRT the number of possible old centers in (b/2,b) is at most C·3^ω(b), with an absolute constant for each solid law, independent of how the bank grows.

For any fixed 0<σ<1, put Y=(log X)^A. Weight a candidate b≤2X by (2X/b)^σ≥1 and sum by prime powers:
```
sum_{b≤2X, P+(b)≤Y} 3^ω(b)
 ≤ (2X)^σ ∏_{p≤Y} (1 + 3/(p^σ−1))
 ≤ (2X)^σ exp(O_σ(Y^(1−σ))).
```
The last estimate needs only comparison with the sum over all integers up to Y. If σ>max(0,1−1/A), the exponential factor is X^o(1). Letting fixed σ decrease to this boundary proves the claim. This is an upper bound for restricted centers, not evidence that the uncounted starts are unrepairable.
