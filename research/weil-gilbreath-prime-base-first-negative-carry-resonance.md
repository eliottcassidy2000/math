# Negative carry-parity resonance first occurs at period six in every odd prime base

[Neményi's alternating-row calculation](https://github.com/eliottcassidy2000/math/blob/fcf1abe6b75da16d9606b4d9c36ba4cb564e4e8e/research/nemenyi-gilbreath-fixed-row-carry-parity-resonance.md) gives a negative Jordan resonance for a period-two row in base 9. Prime base rules out that period-two resonance, but it does **not** rule it out at higher periods. The first negative repeated eigenvalue in every odd prime base q occurs at period six, and it contributes a genuine linear prefactor to the signed endpoint count.

**Conventions.** Digits are read low to high. Use the fixed-row parity-weighted borrow transfer T_d of the cited paper. Its determinant is −q. With centered digit t=2d+1−q and the same basis (1,1),(1,−1) at every site, T_d is conjugate to
```
K(t) = [[t,q],[1,0]].
```
The first basis vector maps to t times itself plus the second; the second maps to q times the first. This gives a common conjugation, so products reduce without changing the spectral type.

## Classification at periods two and four

An odd-length real product cannot have a repeated root because its determinant is negative. For **any even base**, there is no repeated root at any even period: all centered digits are odd, and modulo 2 the trace of the product is the product of the centered digits, hence odd, whereas a repeated root forces the even trace ±2q^(period/2).

In odd prime base, for two centered digits a,b the trace is 2q+ab. The positive repeat requires at least one middle digit (a=0 or b=0), and is scalar only when both are middle. A negative repeat would require ab=−4q; primality forces a digit divisible by q, hence zero, because |a|,|b|≤q−1. This is impossible. More generally at period two in an odd composite base the negative repeat exists exactly for centered digits 2x,2y with xy=−q and |x|,|y|≤(q−1)/2, that is, signed nontrivial factor pairs. In the complex-root case the phase cannot be a rational multiple of π in any integer base: a root of unity would force (2q+ab)/q∈{−1,0,1}, hence ab∈{−3q,−2q,−q}; but ab is a multiple of four in odd base and odd in even base.

For four centered digits a,b,c,d the trace is
```
2q² + q(a+c)(b+d) + abcd.
```
A repeated root again forces a digit zero, by reducing modulo q. Rotate so a=0. At a negative repeat, c(b+d)=−4q. If nonzero, c is not divisible by q, hence q divides b+d. This even integer has magnitude at most 2(q−1), so it must be zero, a contradiction. A positive repeat holds exactly when (a+c)(b+d)=0 after the zero digit is rotated first. Equivalently it is either opposite zeros with the other pair having nonzero sum (defective), exactly one zero with the other opposite pair nonzero and opposite in sign (defective), or opposite zeros with the other pair summing to zero (scalar). To verify the defective distinction, the upper-right entry with a=0 is cq²; if c=0 the product is lower triangular with lower-left q(b+d). Thus the number of defective ordered four-digit blocks is 2q(q−1)+4(q−1)²=2(q−1)(3q−2). This counts ordered blocks including repeats of a shorter block. Exhaustive enumeration at prime bases 3,5,7,11,13,17,19 matched the formula and found no negative repeated root.

## A minimal genuine negative resonance

Write h=(q−1)/2. Take the six-digit word, low digit first,
```
q−1, h, q−1, h, h+1, h−1.
```
Its centered word is q−1,0,q−1,0,2,−2. The identity K(u)K(0)K(v)=q K(u+v) collapses it to q² K(2q)K(−2), which has trace −2q³, determinant q⁶, and a nonzero upper-right entry. This is a negative Jordan block. The digit word has least period six, and no smaller transfer period can give negative resonance by the exclusions above. For m repetitions the exact signed numerator is
```
(T_block^m)_(0,0) = (−q³)^m [1 + (1/q−q)m].
```
Indeed, in the centered basis the original 00 entry is half the sum of all four entries, giving u_1=q²(q²−q−1). Cayley–Hamilton gives the formula with u_0=1. Direct integer products at eight odd primes and m=1,2,3 verify it. For q=3 the low-to-high block is 2,1,2,1,2,0, and the first numerator is 45; the repeated eigenvalue is −27. Dividing by the exact row length M+1 yields exponential parity mixing with a genuine linear factor.

The marked repeated eigenvalue versus scalar distinction is the [clock-versus-cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) theme in a two-state register. The zero-digit rule resembles [the shared unit in separated Cauchy minors](https://github.com/eliottcassidy2000/abstract-structures/blob/1c13eaeea0d23558ab35edf4314560a7763b5bf4/abstract-concepts/staircase-separated-reciprocal-minor-factorization.md), but here it gives an exact merging identity before taking limits. Compare [the Jordan resonance for base 3 modulo 6 in the whole cone](https://github.com/eliottcassidy2000/math/blob/7595dbcab85a70cc2f41941c991b0b52f3641b0c/research/hadamard-odd-base-carry-residue-mixing-mod-six-resonance.md): that averages over rows and uses a different Fourier frequency. None of these is a statement about prime adjacency.
