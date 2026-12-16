# The four offsets: an odd-table lift, an aliquot obstruction, and a CM quarter-turn

## The projective comparison retains a named center

For any integer p take the ordered marks (p−2,p+2;p,p+4). Center by subtracting p; for an odd table modulus m the marked positions are (−2,2;0,4). Three are always units, and the center is not. The reciprocal coordinate sends the center to the well-defined projective point ∞. That does not make all products defined: the homogeneous product of [x:y] and [u:v] is [xu:yv], and (0,∞) and (∞,0) give [0:0]. The two approaches (t,1/t) and (t,2/t) already force different values at (0,∞). Thus adding ∞ to a centered multiplication table does not complete its product, nor can an undetermined projective value be replaced by a zero residue. The signed Collatz tables use the representative and carry separately; this is a boundary on an attempted reciprocal extension, not extra information about orbit descent.

The ordered cross ratio is λ=−1/3. All four marks are mutually distant over Z/m when gcd(m,6)=1. Using the [Legendre j map](https://academic.oup.com/imrn/article/2021/7/5542/5618800),
```
lambda² − lambda + 1 = 13/9
j = 35152/9 = 16·13³/9
j − 1728 = 19600/9 = (140/3)².
```
The three transposition conditions on the cross ratio are λ=−1, 1/2, 2. Here λ+1=2/3, 2λ−1=−5/3, and λ−2=−7/3. The order-three condition has numerator 13. Fixing the four globally named points as a set, a projective transformation is determined by the first three images, and the fourth is correct exactly when the selected permutation preserves the cross ratio. The kernel of the action on six cross-ratio expressions is the Klein four. Therefore the stabilizer has order 4 over Q, order 8 over F5 or F7, and order 12 over F13. At all higher powers of those respective primes it has order 4.

This distinguishes the numerical observer from actual transformations. The scalar j still equals 1728 mod 25 and 49 and still equals 0 mod 169 and 2197. The surplus symmetries lift to none of these. **Even mod 35**, j equals 1728, yet there is no surplus named permutation: the extra transposition is different at 5 and 7. This is a projective version of the signed odd-table wedge failing to pick a common CRT sign. It is not a failure of CRT to combine the local matrices; combining those matrices simply does not permute the four globally named sections.

## 13/20 is an exact marked sub-sum, not a full aliquot ratio

At 20, pick the proper divisors 10, 2 and 1:
```
(10+2+1)/20 = 1/2 + (1+2)/20 = 13/20.
```
The same normalized sub-sum exists at every multiple of 20: select n/2, n/10, and n/20. If the *full* normalized aliquot sum s(n)/n were 13/20 (or 3/20), then 20 would divide n by reduced denominators. But all proper divisor shares for 20 embed into the proper divisor shares for n: use reciprocals of the unchanged divisors d>1 in s(n)/n=Σ_(d|n,d>1) 1/d. Thus s(n)/n≥s(20)/20=22/20, with equality only for n=20. The omitted mass is at least 9/20 after the chosen sub-sum. This is an exact partial-read obstruction, not a claim about an aliquot orbit or a probabilistic decomposition.

There is also a literal polynomial connection, separate from the marked numerator 13 above. At λ=−1/q, the quadratic numerator is Φ₃(q)/q². For prime q, Φ₃(q)=σ(q²). The equally spaced quartet forces q=3, so its 13 is σ(9), and σ(36)=σ(4)σ(9)=7·13=91, with s(36)=55. The factor 20 in 140=7·20 follows from the harmonic discriminant, not from evaluating the aliquot map.

## The same 36-element group, with two different covers

Over C take E:y²=x³−x, with j=1728. The automorphism ι:(x,y)↦(−x,iy) has ι²=[−1]. Its action on E[3] therefore satisfies t²+1=0, irreducible over F3. Consequently E[3] is a one-dimensional F9 module and ι acts by i. Translations by E[3] followed by ι generate exactly
```
E[3] ⋊ C4 ≅ (F9,+) ⋊ <i>,
```
the same group as the order-36 Beal normal closure and the affine square-multiplier group in the Paley(9) atlas. This is a concrete isomorphism intertwining the quarter-turn, not just equal orders.

The map is the composition [3]:E→E with the degree-four quotient x²:E→P¹. Its 36 automorphisms are deck transformations because x² is ι-invariant and [3] kills the translations. At x²=0 and ∞ the quotient ramification is 4; at x²=1 it is 2. Multiplication by 3 is étale over C, so the degree-36 cover has signature (4,4,2) and genus 1. The Beal closure has signature (4,4,3) and genus 4. Thus even the *group plus its named affine action* does not determine intrinsic comparison to the Beal cover: the order-two versus order-three third inertia group is decisive. The elliptic construction is not claimed to split or recover the Beal cover.

Archive starting points: [signed odd-table carry](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md), [the Beal–Paley group card](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md), and [the level-two Beal frame](https://github.com/eliottcassidy2000/math/blob/02ad350f2a10ceea6d5481dcc6dbc3d9fe31d29c/research/ramanujan-beal-equation-ledger-level-two-and-noncm-marked-fibre.md).
