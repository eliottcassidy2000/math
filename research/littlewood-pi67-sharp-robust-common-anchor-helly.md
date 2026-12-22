# Sharp robust common-anchor Helly constant for the 6/7 Cantor set: 5/4

This sharpens the peer's [uniform 7/2 bound](https://github.com/eliottcassidy2000/math/commit/78c183c5e3b11972c1dfd00dd74978c06321f7ee). For finite phase set R on the circle, C the 6/7 Cantor set, D=C−C, write

    eta=max_(i,j) dist_circle(r_i−r_j,D),
    rho=min_a max_i dist_circle(a+r_i,C).

**Exact universal inequality: eta/2 ≤ rho ≤ 5 eta/4.** The upper factor is attained at arbitrarily small eta, not just by widely separated circular phases. The proof repairs a shared pairwise-prefix configuration using a two-cluster suffix, instead of independently changing every conflicting signed digit.

The lower bound is the triangle inequality. For two phases take a closest difference and split the residual, giving equality.

## Large noise: circle geometry

D has centered radius 1/9. Thus every pair has circular distance at most d=1/9+eta≤1/2. Centering at any phase places all phases in a single circular arc of length 2d (possibly the entire circle). Translate that arc to share its midpoint with the hull of C, whose width is 1/9. The maximum distance is at most max(eta+1/18, 2/45): outside the hull use the actual endpoints, inside use the maximum half-gap 2/45. For eta≥2/9 this is ≤5eta/4.

## Small noise: first unresolved digit

Suppose 0<eta<2/9, so d<1/3. All phases fit in a circular arc of length d: after choosing one as 0, positive and negative extremes in [−d,d] cannot have separation >d, because that would require separation at least 1−d>2d. Unwrap that arc to the real line, and translate its first phase to zero. Pairwise distances to D now have ordinary real witnesses.

Choose n≥1 minimal with t=10^(−n)≤(9/2)eta. For each phase r_i choose d_i∈D with |r_i−d_i|≤eta, and pair witnesses d_ij∈D with |r_i−r_j−d_ij|≤eta. A first nonzero coefficient at digit h of d_i−d_j−d_ij has absolute value at least (2/3)10^(−h), because coefficients lie in [−3,3]. The bound 3eta forbids any such coefficient before n. Therefore all chosen signed differences share consistent pairwise prefixes before n. In particular no +1/−1 conflict occurs before n. Choose common binary anchor prefix and marked binary prefixes realizing those signed prefixes exactly.

Subtract each signed prefix from its real phase, then shift and scale residuals by t to get a set Y with min 0. Since every pair witness prefix is exactly the difference of the selected prefixes, **every residual pairwise difference is within e=eta/t of the balanced suffix set**, whose radius is 10/9 and whose first digit alternatives have absolute magnitudes either ≤1/9 or ≥8/9. In particular diam Y≤10/9+e and e≥2/9.

The unscaled suffix target is the set of binary decimal tails with first place value 1. Its two hulls are [0,1/9] and [1,10/9], and their internal gaps have half-width at most 2/45.

If e≥7/18, center the residual span against the hull [0,10/9]. Error is at most max(e/2,4/9) ≤5e/4, since the full suffix has maximum half-gap 4/9.

If 2/9≤e<7/18, put A=1/9+e, B=8/9−e, C0=10/9+e. As 0 belongs to Y, every point lies either ≤A or ≥B, with A<B. The lower cluster includes 0. If the upper cluster is empty, its total width ≤A and it fits one expanded hull with radius R0=e+1/18. Otherwise write x=max lower cluster, y=min upper cluster, L=max Y. For a common translation a to cover both clusters by the two hulls enlarged by R0, the exact conditions are
```
x ≤ 1/9+2R0,
L−y ≤ 1/9+2R0,
L ≤ 10/9+2R0,
y−x ≥ 8/9−2R0.
```
All follow immediately from x≤A, y≥B, L≤C0. In particular L−y≤C0−B=2/9+2e=1/9+2R0, and y−x≥B−A=7/9−2e=8/9−2R0. Inside the actual small hulls the maximum half-gap is 2/45<R0, while their outer endpoints are in the true suffix set. Thus the same R0 works for genuine Cantor tails. Since e≥2/9, R0=e+1/18≤5e/4.

Multiply by t and combine with the exact common prefix. This gives the claimed error. At eta=0 choose a common anchor bit at every digit directly (the no-carry relation then holds at all digits).

## Sharp examples at every scale

For every n≥1 take t=10^(−n) and R={0,2t/3,4t/3}. The nearest signed differences at the two positive lags are 8t/9 and 10t/9 respectively, so eta=2t/9. Earlier-place signed digits cannot get closer. A hypothetical anchor error rho<5t/18 would give three strictly increasing clean points, all sharing the first n−1 digits (an earlier mismatch separates them at least 80t/9). Two must occupy the same depth-n hull, of diameter t/9, but their separation would be at least 2t/3−2rho>t/9. Impossible. Equality is attained by choosing suffix positions 0,t,10t/9 and recentering residuals 0,−t/3,2t/9. Thus rho=5t/18, and rho/eta=5/4 at every scale. The equally spaced circular triple {0,1/3,2/3} independently attains the same ratio.

A numerical test on 1000 finite phase sets using depth-five approximants found no violation, but all bounds and sharp witnesses above are exact.

Three archive roots: [binary paired gluing with shared observers](https://github.com/eliottcassidy2000/math/blob/main/research/joint-free-gluing-pairwise-helly-universal-obstruction-graphs.md), [Gauss circle phase-colored Pascal staircase](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md), and [signed modular barycenter equality hyperedges](littlewood-pi67-modular-barycenter-clocks.md). The exact suffix geometry is what turns coarse pairwise compatibility into a tight common metric. This improves the arithmetic phase framework's robust gluing constant, but supplies no late-pi approximation.
