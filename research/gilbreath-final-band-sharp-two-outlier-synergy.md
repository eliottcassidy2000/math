# The sharp joint advantage of a second parity outlier

The [two-outlier prime census](https://github.com/eliottcassidy2000/math/blob/248a9471dc95ced71e66dc4362722ac178fc8f53/research/gilbreath-final-band-two-exceptions-prime-census.md) exhibits two exceptions saving 54 flips jointly at an actual endpoint. How large can the advantage be, even if **no single exception helps at all**? This is an exact finite question about the [named-lane decoder](https://github.com/eliottcassidy2000/math/blob/822a5f47ff66543fe6682766c54aa1ab85281a22/research/gilbreath-parity-band-allow-one-or-two-outliers.md), not a prime probability. Keeping the shared exception placement is analogous to the atlas distinction between [pointwise and jointly surviving choices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/noisy-report-fiber-and-later-gateway-outages.md).

**Theorem.** On the final band [P,2P), P=2^d with d≥3, let C_t be the least raw edit cost to make the band constant apart from at most t exceptions. Then
```
max (C_1−C_2) = P/2−1.
```
The maximum is attained even with C_0=C_1. In fact equality occurs **only** when the paired raw XOR tape off lane 0 is one of
```
1 XOR x_i,             x_i XOR x_j   (i!=j),
```
where x_i reads the i-th binary digit of the lane index. Thus the exact equality probability in the independent fair raw model is (d+binom(d,2))/2^(P−1). Lane 0 is unconstrained.

## Proof

Off lane 0, raw pair XOR disagreements cost exactly one input flip per lane. A single exception at low address u has target monomial x^u, equal to one on the upset of u. Two exceptions target the XOR of two distinct monomials. The unknown common color makes lane 0 free, so all distances are Hamming distances on P−1 lanes. With zero exceptions or the constant monomial alone one can choose either all-zero or all-one on those lanes, giving C_1≤floor((P−1)/2). This proves the upper bound; equality requires C_2=0 and C_1=P/2−1.

For y=1 XOR x_i, the initial cost C_0=P/2−1. On every nonconstant monomial support which fixes x_i=1, y is identically zero; on the remaining nonconstant supports it is balanced. Thus no single exception improves the cost. The two exceptions at 0 and {i} give cost zero. For y=x_i XOR x_j all nonconstant upsets are balanced or identically zero (if both digits are fixed to one), so only the constant monomial improves, by one. Again C_1=P/2−1 and C_2=0.

Conversely a tape attaining equality must itself be a sum of at most two monomials and must have weight P/2−1 or P/2 off lane 0. A single monomial gives no gain. If one of the two monomials is constant, the weight is P−B−1 with B a power-of-two support size. For d≥3 the weight condition forces B=P/2, giving 1 XOR x_i.

If neither is constant, their support sizes A≥B are powers of two at most P/2 and their intersection size C is a positive power of two. The weight is A+B−2C. For weight P/2−1, parity of this expression forces B=1 (an odd A and B would give an even sum), and the weight equation forces A=P/2. Approximating by that larger monomial costs just one, so equality is impossible. For weight P/2, necessarily A=P/2 since otherwise A+B−2C<P/2. This larger monomial fixes one digit i. The other cannot fix i, since that would yield weight A−B. Its overlap is B/2, so choosing x_i alone costs only B. To meet C_1=P/2−1, the power B must be P/2, and the two monomials are distinct single digits. That completes the classification. The two forms give distinct punctured words (their differences are affine functions), and the paired XOR bits on the P−1 charged lanes are independently fair. Hence the probability formula.

If a tape is h lane flips from one of these equality words, the two individual distance functions are 1-Lipschitz, so its advantage is at least P/2−1−2h. This is a deterministic near-extremal construction; it does not assert such a word occurs on actual prime gaps.
