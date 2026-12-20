# The fixed-mass CRT score set has Hausdorff dimension at most 6/7

The [binary mass-fiber construction and lexicographic score rule](https://github.com/eliottcassidy2000/math/blob/7676447b737762470c777ba98757b7144d3e71c6/research/littlewood-gilbreath-crt-mass-fibers-score-lexicographic.md) show that very many cube-separated banks share a mass, while their scores remain distinguishable. There is a geometric restriction on the *entire* score set, not only that binary subfamily: for fixed sufficiently small mass and a fixed common background, the attainable scores of all tails satisfying x_(i+1)≤C x_i^(4/3) have Hausdorff dimension at most 6/7. In particular they occupy no interval, even though the binary construction gives uncountably many distinct scores in the crossover range.

## One cylinder

Fix any admissible initial segment in the tail and let s be its remaining mass. The largest remaining weight x satisfies

    0 ≤ s−x ≤ 2C x^(4/3) ≤ 2C s^(4/3),

since all later ratios are <1/2. The next shifted reciprocal denominator 1/x therefore lies in an interval of length O(s^(−2/3)), by subtracting 1/s from 1/(s−2C s^(4/3)). This bounds the number of children in the entire prime tree, without any prime-count estimate. Their new remainders are at most 2C s^(4/3).

The score of any completion in this cylinder differs from the score of one fractional slot of mass s by O(s^(7/3)), uniformly over the fixed initial segment. For each channel j=1,2,4, the elementary product estimate gives

    0 ≤ ∏(1−j x_i) − (1−j s) ≤ j² Σ_(i<k) x_i x_k.

The pair sum is at most s(s−x) because every pair includes at least one non-leading slot. The prefix's three product coefficients are bounded by 4,4,1. Thus the whole cylinder's score diameter is ≤K s^(7/3) for a constant depending on C only. This sharper exponent comes from keeping the common mass and the large first slot; an O(s²) envelope would not give the stated dimension bound.

## Iterated cover

For any exponent β>6/7, weight a node of remainder s by s^(7β/3). Its children have total weight at most

    Kβ s^(−2/3) (s^(4/3))^(7β/3)
      = Kβ s^(28β/9−2/3).

Relative to the parent this has factor Kβ s^(7β/9−2/3), tending to zero. Along every branch the remainders tend to zero uniformly (once the root is sufficiently small, each step at least halves the remainder). Hence from some common depth onward the weight sum falls by at least a factor two per level. The level cylinders have diameters tending uniformly to zero and cover all infinite-tail scores; finite-tail scores are countably many and contribute zero Hausdorff β-measure. This proves the dimension bound.

The same proof with spacing x_(i+1)≤C x_i^α, 1<α<2, gives the upper bound (2−α)/[(1+α)(α−1)] when that is informative. No matching dimension lower bound is claimed. Neither uncountability nor empty interior establishes anything about equality of optimizer scores at different prefixes, or about actual consecutive primes.
