# Every fixed odd prime eventually drops out of the remaining twice-prime Pell indices

This continues the [remaining-rail classification](https://github.com/eliottcassidy2000/math/blob/ca2a1942ce7283a8499fe1877e4c979b38d18002/research/heraclitus-erdos935-twice-prime-kernel-one-remaining-pell-rail.md) and the independent [twice-prime classification with exclusions at 3 and 5](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md). On the remaining family the start is n=4P_(2j)², and its center is A_(4j); the required condition is that A_(4j) has prime squarefree kernel.

**For every fixed odd prime ℓ, only finitely many qualifying j are multiples of ℓ.** Thus along an unbounded sequence in this sector, the smallest odd prime divisor of j, if any, must go to infinity. In addition to the team's exact exclusions at 3 and 5, **7 never divides j**.

Suppose ℓ|j and put U=A_(4j/ℓ). By the Pell norm-one identity and Chebyshev composition,
```
A_(4j)=T_ℓ(U)=U C_ℓ(U),  C_ℓ(X)=T_ℓ(X)/X.
```
The constant term of C_ℓ is (−1)^((ℓ−1)/2)ℓ, so gcd(U,C_ℓ(U)) divides ℓ. Hence if U C_ℓ(U) has prime squarefree kernel, one of U and C_ℓ(U) has squarefree kernel supported on {ℓ}. This statement remains valid when the total prime itself is ℓ. A prime outside {ℓ} cannot occur to an odd exponent in both factors.

The first alternative means U=c z² with c=1 or ℓ. Since the companion index is a multiple of four, U²−2P²=1. The resulting equation c²z⁴−2P²=1 is a fixed nonsingular genus-one integral-point problem for each c. For example (x,y)=(2c²z²,4c²zP) gives y²=x³−4c²x. Siegel finiteness bounds the number of z, hence of indices, independently of the unknown kernel prime.

For ℓ≥5 the second alternative gives C_ℓ(U)=c z², again c=1 or ℓ. The polynomial C_ℓ has ℓ−1 distinct complex roots, because T_ℓ has simple roots and the zero root is removed exactly once. This hyperelliptic curve has genus (ℓ−3)/2≥1. Siegel yields finitely many integral U. In particular this is qualitative finiteness per ℓ, not a uniform cutoff in ℓ. It does not exclude powers of 2 as indices.

For ℓ=3, every prime divisor of U is 1 mod 16 by the earlier gate, so gcd(U,C₃(U))=1. The even-index companion U>1 is never square (as in the previous note), while C₃(U)=4U²−3 lies strictly between (2U−1)² and (2U)² for U>1. So 3 is excluded with no exceptions.

For ℓ=7 the same gate makes the factors coprime, and C₇(U) is strictly between consecutive squares for every U≥2. In fact set W=8U³−7U; then
```
C₇(U)=64U⁶−112U⁴+56U²−7=W²+7(U²−1),
0<7(U²−1)<2W+1.
```
The inequality follows from 16U³−7U²−14U+8>0 for U≥2. Again U is not square, so 7 is excluded with no exceptions. This adds an exact finite obstruction without identifying whether the remaining unbounded sector of #935(iii) contains any all-start counterexamples.
