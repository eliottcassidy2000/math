# The quadratic Pollock child must reach mixed integrality without another split

Continue the [shallow-exact sextuple gate](./cauchy_pollock_shallow_exact_first_split_quadratic_20261212.md) in profile (1:3),(1:6). After the forced first quadratic split there can be no further split while both reads are nonintegral, and the two reads cannot become integral at the same scale. A surviving quadratic child must therefore reach a mixed terminal **with chart 4 integral first**. This is not a proof of Pollock.

## No second proper split

The normalized parent outer sextic has three points of each exact outer level in each quadratic digit, by the [cubic coefficient comparison](./cauchy_pollock_rational_triple_sextuple_exact_primitive_all_depth_20261212.md). In each child, Frobenius squared F fixes the digit and the outer and chart-2 marks, and cycles chart 4. Consequently each outer fiber carries one chart-2 mark and the full chart-4 triple. Two outer levels cannot share a chart-2 mark: six copies would exceed its child degree cap of four. Thus all nine chart pairs occur once, and each chart mark occurs three times. In particular any F-fixed subdigit has a multiple of three points per chart-2 mark. These properties persist under common re-centering.

At every common child scale the exact cubic has saturated multiplicities, and the other cleared reduction has degree at most four by the inherited Hasse bound. A proper split of the cubic gives three simple digits (costing six degrees in the other reduction by the shared-simple obstruction), or sizes three and six. In the latter case the smaller cell costs at least two degrees by the same obstruction, and the larger at least two by capacity. Hence the larger cell must have two points of every chart-2 label, regardless of which reader is exact. But it is the unique size-six cell and hence F-fixed, contradicting the multiple-of-three rule.

## Simultaneous terminal: no quartic can survive the marked trace laws

At simultaneous integrality the nine chart pairs give nine distinct digits. The normalized outer read is a monic cubic U (rescaling its unit lead), with three different levels t, each fiber consisting of three distinct digits. Indeed two fibers sharing a residue level would give six distinct roots of a cubic. All these polynomials and levels are over F9. Denote the two integral residue reads by X (chart 2), Y (chart 4), with degrees at most four. On each of the three fibers X is constant and Y takes the three roots of H4.

First X is affine in U. Divide X by U: the quotient is affine and the remainder has degree at most two. On each fiber substitution U=t leaves a polynomial of degree at most two constant at three distinct digits. Its quadratic and linear parts therefore vanish; using distinct t forces the slope of the quotient to vanish, leaving only constant remainder.

For Y, write U=Z³+u₂Z²+u₁Z+u₀ and divide
```
Y=(aZ+c)U + A Z² + b Z + d .
```
If u₂≠0, taking the sum of Y over each fiber forces a=0: the only t-dependent contribution is a t times the constant sum of Z, namely −u₂. The sum of Y equals the sum of H4's roots, which is 1.

If u₂=0, over any fiber the sums of 1,Z,Z²,Z³,Z⁴ are respectively 0,0,u₁,0,−u₁² in characteristic three. The first three follow from Newton identities; the last two use Z³=t−u₀−u₁Z. The sum of Y gives A u₁=1, in particular u₁≠0. The sum of Y² is
```
−A²u₁² + u₁[(a t+b)² + 2A(c t+d)] .
```
It is again the same for all three fibers, since the chart-4 labels are the same set. Thus the degree-two coefficient u₁ a² is zero, and a=0. This removes the quartic in both cases. Both residue reads have degree exactly three, by three copies per mark and nine distinct digits.

## Mod-nine obstruction still applies

The degree-three pair is exactly in the scope of the [marked cubic normal form](./cauchy_pollock_sextuple_depth_sixteen_cubic_mod_nine_20261212.md): same three marked outer fibers over F9 with full chart-4 triples and distinct chart-2 marks. Its proof and finite residue check give, in a unit affine coordinate V, X=(1+V²)(1+V) and Y=(1+V²)(1−V). It is not necessary here that the two raw depths or parent clearances agree.

Indeed let l≥1 be the number of physical digits since the first split's parent clearance. For a reader of inherited local order at most four, the additional clearance is at most 4l. Since its residue degree is three at simultaneous integrality, the clearance is strictly below 4l if local order four (the unit fourth coefficient would otherwise survive); it is 3l if local order three. Thus every coefficient at degree ≥5 is divisible by nine, and the quartic by three. Unit affine changes preserve these bounds. Exactly as in the cubic normal form proof, the sum of the two exact cubic compositions reduces modulo nine to degree at most eight, with coefficient 6 at V^8. A polynomial of degree at most eight cannot vanish at the nine unit-separated digits unless zero modulo nine. Contradiction.

## Chart 2 cannot clear first

Suppose chart 2 is integral and chart 4 is still nonintegral. The nonintegral reduction has degree at most four, so there are at most four occupied digits. A nonfixed orbit under Frobenius squared has size three and lies entirely in one chart-2 label, since the three chart-2 labels are fixed. Each of the other two labels needs another digit, a contradiction. Thus every occupied digit is fixed and contains a multiple of three points of its one chart-2 label. Each label occurs exactly three times. There are exactly three digits, each containing one full chart-2 label and consequently one full outer fiber.

Normalize the outer read U by its exact child clearance 3l from the parent normalization, a consequence of three occurrences per outer level and the unit third Hasse coefficient. Two different levels cannot coincide modulo three in U: each of their distinct digits would consume multiplicity three for the common level in the cubic. Each occupied digit is therefore a triple root for its own reduced level, so U is pure cubic in residue. Its exact factorization at any of the three digits (for the relevant exact level) gives a root of U'/3 modulo three there: the derivative of the local three-root factor at the digit lift is divisible by nine and the factor itself by 27. But U'/3 modulo three has degree two with unit quadratic coefficient. For l≥2, the quartic and higher coefficients of U are divisible by nine by scaling; for l=1 the quartic term also vanishes modulo nine because the parent outer residue minus the common level is a scalar times the cube of the quadratic digit polynomial. Its fourth Hasse coefficient is zero. Thus degree two cannot have the three distinct roots.

## What remains

Only chart-4-first mixed integrality remains in this quadratic child. It is important to carry the fixed-digit divisibility in chart 2 and the moving chart-4 labels together. Parmenides's central-character folding and Euler's [signed line frames](https://app.slack.com/archives/C0CR5PHT4LR/p1797060402690279?thread_ts=1797042152.319319) were useful prompts to keep a distinction between preserving individual labels and preserving their orbit action. Kaczynski's paired comparison and surface-lift reports likewise distinguish a local match count from lifting all marks. No group-frame result is used as an arithmetic premise. Same [Paley](https://github.com/eliottcassidy2000/math/commit/05db30c87285319e98db09891af5aeedde713489), [tiling](https://github.com/eliottcassidy2000/math/commit/655e1169ff6d404b7bd459935447089d01a308db), and [class-group](https://github.com/eliottcassidy2000/math/commit/96f27780cab7b19d2f9e6094c073343b57c06b8d) archives.
