# Bounded-length third Collatz square joins lie in a finite integral-point bank

Fix the [two sharp 32-step tapes](https://github.com/eliottcassidy2000/math/blob/5593eaf8d5f76246eb78f2c93e02a8ba526f970a/research/collatz-shared-square-joins-sharp-31-32-pell-witness.md). For any fixed horizon H, only **finitely many common integer seeds** of that pair can have a third smaller-source raw-square join of length at most H at a rising step of a later 110 block on the initial ascent. This includes both landings j=4 and j=5, as well as all j=3q+r with q≥1, r=1,2. One can effectively bound the seed by constructing a finite bank of explicit nonsingular integral cubics. No signed-table seam is assumed. This is eventual exclusion at a given horizon, not an exclusion of all seeds or a computed improvement to the [69/75 cutoff](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md).

## A dyadic certificate that the third zero cannot coincide

Keep B=n+5 on the shared ray. In the notation of the original pair, P=14755320499, J=3486784401, K=92064214136, and the first two square sums are
```
L1(B) = (PB−K)/(2J)
L2(B) = [3(PB−K)−20J]/(4J).
```
Their zeros K/P and (K+20J/3)/P have 2-adic valuations 3 and 2: P and J/3 are odd, K/8 is odd, and 20J/3 has valuation 2.

At j=3q+r with r=1 or 2, the landing has affine form A B−d, with A=3^(2q+r)/2^j and d=7 or 10 respectively. A reverse tape of length l with h odd inverses has source (2^l(AB−d)−c)/3^h, c a nonnegative integer. The update for c is doubling on an even inverse and c↦2c+3^h on an odd inverse, updating h afterward. If h=0 the source is larger, not a smaller rival, so h≥1. The third raw sum is
```
L3(B) = [(2^l+3^h)(AB−d)−c]/3^h.
```
Its unique zero is 2^j[d(2^l+3^h)+c]/[3^(2q+r)(2^l+3^h)]. The denominator is odd, so the zero has valuation at least j≥4. It cannot coincide with either old zero. This mark works even on the no-seam part of the Pell ray and does not use a search over tapes.

## Keep one B across the three squares

If L1(B), L2(B), L3(B) are all integer squares, the product has an integer square root Z. Pick Q>0 clearing the denominators of the product as a rational polynomial (multiplying by Q² is enough). The shared-seed certificate is the necessary integral point
```
(B, QZ) on W² = Q² L1(B)L2(B)L3(B).
```
The cubic is separable by the dyadic test. [Siegel's theorem](https://link.springer.com/book/10.1007/978-88-7642-520-2) makes its integral-point set finite, rather than just sparsifying a modular survivor class. To make the reduction effective, write the right side aB³+bB²+cB+d. The substitutions x=aB, y=aW give y²=x³+b x²+ac x+a²d. Then X=9x+3b, Y=27y give a short integral Weierstrass equation. The [Baker–Coates effective integral-point theorem](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/integer-points-on-curves-of-genus-1/2E2195CEC3D50EA56836A7F0945603B3) provides an effective bound, although that general bound need not be practical for these coefficients. Multiplying the three forms is only a necessary screen: survivors still need the factors separately square and actual trajectory replay.

There are only finitely many landings to include at fixed H. Along a legal positive reverse tape, both inverse operations are at least the odd inverse x↦(2x−1)/3. By monotonicity the source is at least (2/3)^l(AB−d+1)−1. To beat B−5 this requires A < (3/2)^l +(d−1)/B < 2(3/2)^H for B≥8^7. Since A=(9/8)^q (3/2)^r, this bounds q effectively before any tape enumeration. Thus finite tape length gives a finite integral-point bank uniformly over all seed rungs.

The transfer from the [Smith contact bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/410463695a152ed8c9152a65868f087366c7abe5/sources/project04-switching-smith-minors-pruned-lower-envelope.md) and the [named crown deficit ledger](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md) is the requirement that every certificate use the *same* underlying address. Here the three tests are evaluated at one B, not independent Pell exponents. The crucial extra ingredient is the 2-adic distinction of their formal zeros, which prevents collapse to a conic. The conclusion has no force for unbounded H and does not establish general Collatz descent.
