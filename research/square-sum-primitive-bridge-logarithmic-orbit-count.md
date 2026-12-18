# Exactly how many primitive Pell routes an admissible offset gives

Use the [split/sign classification](https://github.com/eliottcassidy2000/math/blob/9b8dac1d25b3bdc08cacf481f8cf4c4e0cb8d20e/research/square-sum-5-to-18-primitive-offsets-quadratic-sign-classification.md) for the named 5→18 bridge. Write h=23^e m, 23∤m, and suppose h is admissible. Let k count the distinct primes of 13m and eta=24+5√23. For fixed h, the number of **distinct primitive scales** g up to G is exactly, asymptotically,
```
2^k log(G)/log(eta) + O(2^k log(2h)).
```
In fact the error can be centered in h:
```
2^k log(G/h)/log(eta) + O(2^k)     (G≥h),
```
with an absolute implied constant. In particular h=1 gives two rays, h=13 still gives two, and h=29 gives four. This distinguishes a new seed at fixed offset 13 from an additional independently selectable split prime.

## Explicit count and the conjugation issue

Set alpha=23g+6h+y√23, with y>0. Its norm is 13h². For each distinct split prime p in 13m, select one of its two prime ideals to carry the entire valuation. The factor 13 is always present, whether or not it is already in h. There are exactly 2^k choices, and the ramified part at 23 is fixed. Each ideal is principal (as in the cited proof), and the prescribed sign condition lets a totally positive generator realize the required congruence. Multiplying it by eta preserves the congruence and primitivity. All positive generators of that ideal with positive conjugate are in one such unit orbit: their quotient is a totally positive norm-one unit.

Choose the unique representative alpha_0 in [h√13,eta h√13). Then use alpha_n=alpha_0 eta^n. Positive y imposes alpha_n>h√13, and positive g imposes X=(alpha_n+13h²/alpha_n)/2>6h. On this branch the latter condition is alpha_n>h(6+√23). The upper bound g≤G is exactly
```
alpha_n ≤ (23G+6h)+sqrt((23G+6h)^2-13h²).
```
Consequently the exact number per shore choice is the number of integer n in an interval open at the lower endpoint and closed at the upper. For G≥h its length is log(G/h)/log(eta)+O(1) uniformly in both variables: the lower bound is a constant times h and the upper bound is bounded between 23G and 58G. Flooring therefore gives the claimed sum.

There is no division by two for conjugation. For one given g, y>0 determines alpha uniquely; it cannot generate two different ideals. Conjugate shore choices instead contribute separate **positive** rays. In the old description using signed powers eta^n of a single seed and |y|, those rays were the forward and backward branches. The two-shore choice is also the exact relative of the archive's [keep-the-two-signs square-registry distinction](https://github.com/eliottcassidy2000/math/blob/6b580f18651e6fcdfd6ad606796a294b2e331282/research/square-sum-345-prime-square-scaled-bridge-2311.md): retaining the ideal shore before taking positive height explains the multiplicity rather than treating every split sign as redundant.

For the full width h=13 the two seeds 55+6√23 and 630+131√23 are conjugate up to an eta shift; they contribute the two primitive rays, whereas the other two reduced seeds are the same old h=1 orbits scaled by 13 and are excluded by primitiveness. This theorem concerns the fixed named sparse graph interface, not the full square-sum graph or GRH.
