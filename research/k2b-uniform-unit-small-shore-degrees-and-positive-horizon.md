# Exact small cases of the uniform-shore K_(2,b) degree law

The [uniform-shore theorem](https://github.com/eliottcassidy2000/math/blob/f10369522ace27c08eea0a0c9d721fe984dc38d4/research/riemann-k2b-uniform-shore-unit-exact-field-degree.md) gives degree b+1 for b≥5. The endpoint b=4 also has bound b+1, but b=3 separates the unmarked and positive-real versions.

| Large shore b | Units, no sign requirement | All root-free bonds positive at one real place |
|---:|---:|---:|
| 1 | 2 | 2 |
| 2 | 2 | 2 |
| 3 | 2 | 3 |
| ≥4 | b+1 | b+1 |

The model requires each large-shore vertex to carry the same unit up to sign. This is not a claim for arbitrary nonuniform charges.

## Integral value rigidity for five consecutive tests

As in the earlier proof, normalize by the common unit. Subsets of b signed copies of 1 give an interval of b+1 consecutive sums; splitting the two small vertices gives every `α+k` in that interval as a unit. After translating, the monic minimal polynomial takes only ±1 at 0,1,…,b. If b=4, distances ≥3 force the values at 0,1,3,4 to be one sign a. The fourth forward difference is 6(f(2)−a), which must be divisible by 4! for **any** integer polynomial (expand in powers, or use the integer binomial-coefficient identity for finite differences). Thus it is zero, since the only other possibilities are ±12. All five values coincide and the degree is at least five. The earlier product equation gives equality, including the positive-real statement.

## Three- and four-term runs

Over Q not even two consecutive integers can both be units, so degree one never works here. Write φ=(1+√5)/2. The three consecutive translates φ−1, φ, φ+1 are units and positive, giving b=2 (and the first two give b=1) with all large-shore charges +1. The other small vertex balances and is marked as root.

For b=3 without positivity, take α=−φ² and all large charges +1. Its translates from α through α+3 are all units: the four magnitudes are φ², φ, φ−1 and (φ−1)². For a positive-real witness of degree three take the positive root of F(t)=t³+4t²+3t−1. The polynomial is irreducible by the rational-root test and F(0),F(−1),F(−2),F(−3) are respectively −1,−1,1,−1. Hence α,α+1,α+2,α+3 are positive units at that real root.

To exclude a degree-two positive-real witness at b=3, first note that the root must be on the small shore. Otherwise the b−1 other large-shore singletons and both small-shore singletons, all of which define bonds at b=3, are positive. Choose the common unit positive; the large-shore total is then proportional to b or b−2, so those totals cannot balance. With the root on the small shore all large units have the same positive sign, and normalizing makes them all +1. The nonroot small charge α is positive. Its quadratic minimal polynomial must take values ±1 at 0,−1,−2,−3. The outer valuations are equal by input distance 3, the two inner values then agree by the vanishing third difference. Because the polynomial is monic of degree two, its endpoint values are +1 and inner values −1, so F(t)=t²+3t+1. Both roots are negative, a contradiction.

## Equivalent unit-run statement

For α of exact degree d the maximum length of a run of consecutive translates all of which are algebraic units is 1 at d=1, 4 at d=2,3,4, and d at d≥5. If positivity of the entire run at a chosen real place is required, only the degree-two value changes, to 3. Upper bounds follow from the same value rigidity (plus the quadratic argument for positivity). For exact degree four and four positive translates, take the positive root of t(t+1)(t+2)(t+3)=1: y=t(t+3)=√2−1, and the quadratic over Q(√2) has discriminant 5+4√2 of norm −7, so its degree is four. For d≥5 the product polynomial for d consecutive translates is irreducible by the proved degree bound and has a positive root.

This is an arithmetic bound on an exact shared-unit model, not a claim about Frobenius lifts or the nonuniform graph optimum.
