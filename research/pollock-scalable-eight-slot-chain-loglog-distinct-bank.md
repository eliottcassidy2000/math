# A scalable eight-slot chain cuts Pollock's interval bank to log log slots

The [sparse-digit gap ladder](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md) turns a fixed chain into consecutive values when its largest gap fits the current interval. A **scalable** chain gives a stronger bound. For every M, there is a single two-moment fiber of lists with pairwise distinct positive indices that realizes M consecutive shifted tetrahedral totals at total-index cost O(M^(1/3)), using
```
8 log_(3/2)(log M) + O(1)
```
slots. The sum of squares is O(M^(2/3)). This is an actual interval, not a congruence result, but slot count still grows and does not settle pointwise Pollock coverage.

## Build a moving pair and let a cubic Moore star absorb the squared norm

Write F(n)=(n³−n)/6. For integer H≥56 choose R in [4H²,4H²+196) with R≡105 mod 196, i.e. R≡1 mod 4 and R≡7 mod 49. At each t=14,28,…,14 floor(H/14), use the moving pair 7H±t. Fill three reflected pairs of center 3H using
```
x₁²+x₂²+x₃² = R−t² .
```
The radius is positive, congruent to 1 modulo 4, so Legendre's three-square theorem gives integer offsets. It is 7 modulo 49. No offset can be zero: otherwise −1 nonsquare modulo 7 forces both surviving offsets divisible by 7. No two absolute offsets can agree: then −2 nonsquare modulo 7 forces the same contradiction. This is the [distinct-square local mark](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_octa_distinct_prime_centres_large_sieve_20261210.md) applied to a whole moving lane. Each absolute offset is less than 5H/2, so the six padding indices are positive and below 11H/2, whereas the moving pair starts at 6H and is distinct.

The two moments are constant:
```
sum indices = 32H,
sum squared indices = 152H²+2R.
```
The cubic output follows from F(m+x)+F(m−x)=2F(m)+m x²:
```
ΣF = 2F(7H)+6F(3H)+3H R + 4H t².
```
It is a chain on one physical eight-slot fiber with largest gap at most **112H²** and span at least **2H³**. Indeed if t=14j the gap is 784H(2j−1), and the largest t is at least H−14; for H≥56 compare the extreme square values. The fourth, moving pair encodes the direction along the chain, while the three-direction star supplies the squared norm without changing the lower moments. The two centers are essential: equal centers would erase the moving pair's effect on the cubic total.

## Overlap without adding a fixed radix

Start from any sufficiently long fixed interval, possible with a constant number of slots by the [distinct thirteen-choice block](https://github.com/eliottcassidy2000/math/blob/42f61a2e34e85bfa843376085c9f025716d2be22/research/pollock-variable-scale-fifteen-digit-bank-and-distinct-thirteen.md). Given length L, take H=floor(sqrt(L/112)). Choose the start large enough that H≥56. The chain's translates of the old interval overlap since the largest gap is at most L. The new length is L plus the chain span, hence is comparable to **L^(3/2)** with absolute constants. The recurrence log L_new=(3/2)log L+O(1) gives the stated slot count. On the last rung, reduce H to the smallest allowed value reaching the required M; the span is monotone in H and comparable to H³, so this avoids a superlinear overshoot. The sum of H's is O(M^(1/3)), because earlier rung sizes decrease at least geometrically when read backwards.

Translate each new block just beyond all earlier indices. On a single two-moment fiber, translation changes every cubic total by the same constant, so the chain gaps are unchanged. Its shift is O of the sum of earlier H's, and the total shifted index cost is still O(M^(1/3)) by geometric decay, even after counting each earlier H once per later block. The same argument gives the square-moment bound. This makes all output lists globally pairwise distinct. All lower moments remain fixed across the branching choices.

This construction turns the [three-direction square-box architecture](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) into an exact interval-building step. It still respects the [fixed five-slot obstruction](https://github.com/eliottcassidy2000/math/blob/853c2e16af08ea18fada1beda302bab9ec4eabcc/research/pollock-fixed-moment-fiber-slot-and-parity-obstruction.md): the number of blocks is unbounded, even though their growth is now much faster than a fixed radix.
