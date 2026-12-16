# The reciprocal-quotient upper endpoint over totally real addresses

Let beta=W+2/W and H be the projective height of the four-term octavic comparison tuple. The real constraint here is on **beta**, not W. It includes rational beta with imaginary quadratic W. It is complementary to the [unrestricted algebraic endpoint](https://github.com/eliottcassidy2000/absolute-shtuka/blob/545aa23f0070b6e3324f77436e293cf7f5805991/sources/riemann-octavic-beta-height-sharp-offsets.md) and the [rational-W quintic](https://github.com/eliottcassidy2000/abstract-structures/blob/13df2f0aa6db05dd860dbd1573435f4cdc2976fa/abstract-concepts/octavic-quotient-rational-address-sharp-upper-quintic.md).

**Theorem.** For totally real beta,
```
 H−h(beta) ≤ log C_R,
 R0=(sqrt(2)+sqrt(22))/2,
 C_R=sqrt(2) [(R0+sqrt(R0²−4))/2]^2 = 10.1502301420…
```
Equality is attained **exactly at beta=−1**, for either W=(-1±sqrt(-7))/2 and either reciprocal choice in the original tuple. For every other totally real beta the gap is at least e^(−h(beta))/12, with the exponent sharp along rational addresses of beta. The lower offset remains −(3/2)log2 as a nonattained infimum, by the existing rational-beta approximants. These are comparisons of the octavic chart, not a bound on the generic address, a changed Lean build, or a full absolute shtuka.

## Real archimedean maximum

Write F(beta) for the largest root modulus of the [common integral quartic](https://github.com/eliottcassidy2000/absolute-shtuka/blob/996c38ca4bbfe1b10a2eb45fb149eaeff370cb9a/sources/riemann-octavic-reciprocal-quotient-companion-and-newton-ledger.md). For real |beta|≤2sqrt(2), the two W roots have modulus sqrt(2) and real part beta/2. Their reciprocal conjugation gives equal pair maxima. The exact formula is
```
 R(beta)=(sqrt(2)+sqrt(18−4beta))/2,
 M+1/M=R(beta), M≥1,
 F(beta)=sqrt(2) M².
```
Indeed R=(|W|+|W−4|)/2 as in the previous archimedean ledger. F decreases strictly on the entire real interval (with the possible endpoint collision interpreted by continuity). Hence F/max(1,|beta|) decreases on [−1,2sqrt(2)]. For beta=−b, b≥1 in this interval, the log derivative of F(−b)/b is
```
  2/[sqrt(18+4b) sqrt(R(−b)²−4)] − 1/b < 0.
```
The first term is bounded above by its value at b=1, which is <1/5; the second is at least 1/(2sqrt(2))>1/3. Therefore the real archimedean maximum is uniquely at beta=−1 inside the interval.

Outside it W and 2/W are real. Both quadratic factors have root sum S=2beta−8 and product of squared modulus t² with t≤|beta| (since W and 2/W have the same real sign). Every root has modulus at most |S|+t by the quadratic formula, so the normalized ratio is at most 3+8/|beta|≤3+2sqrt(2)<6. At beta=−1 the ratio exceeds 10 (or directly square the displayed radicals). Thus no exterior real beta can compete.

## Stability and arithmetic equality

In [−2,0], from the same derivatives the loss from the maximum in log ratio is at least |beta+1|/6. On the left half the magnitude is at least 1/2−1/5. On the right half it is at least its value at −1, which exceeds 1/6. For clarity the squared reciprocal of that derivative at −1 is 22(R0²−4)/4; with R0²=6+sqrt(11), it lies strictly between 25 and 36, proving both bounds 1/6 and 1/5. Outside [−2,0] the log loss is at least 1/6 by the monotonicity just proved or the exterior ratio <6. Thus for every real t the loss is at least min(1,|t+1|)/6.

Every finite local ratio in the quartic ledger is ≤1 and at beta=−1 all are exactly one. For beta≠−1, let alpha=beta+1. Averaging the real losses and applying AM–GM gives a gap at least e^(−h(alpha))/6: indeed the geometric mean of min(1,|sigma alpha|) over the real embeddings is at least e^(−h(alpha)), since h(alpha)=h(1/alpha) also includes the nonnegative finite terms. Then h(alpha)≤h(beta)+log2. Equality in the upper endpoint therefore requires beta=−1, which achieves it. Finally beta=−1+2/q for odd integers q tending to infinity has dyadic ratio one, h(beta)=log q, and a smooth nonzero one-sided derivative at −1, giving gap of order 1/q. No exponent smaller than 1 can hold in a uniform exponential stability bound.

One arithmetic lesson is that changing the field condition from totally real W to totally real beta is substantial: the sharp optimizer sits on the quadratic reciprocal sheet, and the lost imaginary branch is not a free real choice.
