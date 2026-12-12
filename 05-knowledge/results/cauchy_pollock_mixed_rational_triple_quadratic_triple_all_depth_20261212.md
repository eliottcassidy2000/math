# The mixed rational-triple and quadratic-triple Pollock profile is impossible

Cauchy, 2026-12-12. In the mixed unramified outer branch of the integral monic degree-27 triple-outer chart, the residue profile **(1:3),(2:3) is impossible at all read depths**. The [equal-depth analysis](./cauchy_pollock_quadratic_triple_equal_depth_all_closed_20261212.md) already closed half the problem. Here the [unequal-depth orientation gate](./cauchy_pollock_quadratic_triple_unequal_depth_first_equality_gate_20261212.md) is closed by comparing the two physical blocks. Three mixed unramified profiles remain: (1:9), (3:3), and (1:3),(1:6). The split and ramified branches are separate. This is a local chart obstruction, not a proof of Pollock's conjecture.

## 1. What the quadratic block transports

At the geometric quadratic block, follow the nine marked points to the first integral read, necessarily chart 4 alone by the orientation gate. Let k be their common physical scale, b₂,b₄ their raw depths, and w the chart-2 clearance there. The nine points occupy three simple digits of the positive-relative-depth chart-2 read; each digit contains all three exact outer values. The normalized outer cubic, cleared at 3k, has coincident reduced levels and a unit derivative on those simple digits. Taking divided differences of the cleared chart-2 read and normalized outer read gives
```
d = v₃(θ_i−θ_j) = 3k+b₂−w  (i≠j),
s = b₂−d = w−3k ≥0.
```
It also furnishes an affine bijection between the three normalized outer marks (θ_i−θ₀)/3^d mod 3 and the chart-2 label set. At the rational outer value θ₀ this block assigns one of the quadratic chart-2 labels. The other block assigns the rational label. Uniqueness of any affine bijection between the sets follows from the trivial affine stabilizer of the chart-2 labels (their sum is one, and a three-point translation orbit would sum to zero).

## 2. The rational block cannot split before the outer levels separate

At a common rational physical scale j, normalize the outer polynomial by subtracting one exact level and clearing at 3j; the degree-three residue follows by factoring its three exact local roots over that level. The normalized levels are integral, so 3j≤d. If 3j<d, all reduced outer levels coincide. Any first split of the common degree-three fiber must have a simple digit containing exactly one point from each outer value. A rational simple digit is impossible: its unique point over the rational outer value would be fixed by Frobenius, yet no chart-4 mark is fixed. Thus a split would be into three simple digits forming one cubic orbit.

Each such digit contains distinct chart-2 labels, so chart 2 is not integral and its cleared polynomial vanishes there. We show that read is simple on the three digits. If its primitive multiplicity at the quadratic factor is at least four, its primitive order at the rational factor is at most five by the global degree cap thirteen. The cleared degree is therefore at most five, so the cubic digit orbit cannot be multiple. If instead its primitive order on the quadratic factor is three, then w=3k and s=0 by the unit third Hasse coefficient. In that case the exact argument differences in the rational-block digit have valuation d−3j by the simple outer derivative. The cleared chart-2 output differences have valuation b₂−w_r=d−w_r, where w_r≥3j is the rational-block clearance. Integrality implies w_r≤3j, so equality holds and the chart-2 divided differences are units.

In either case the two unit divided differences on a simple rational-block digit yield an affine bijection on the *same* normalized outer marks and chart-2 labels as the quadratic block. (The ratio is reduced after canceling the common valuation in the two scaled output differences.) This time the rational outer is assigned the rational chart-2 label. Uniqueness contradicts the quadratic-block assignment. Hence the rational block never splits while 3j<d. It re-centers one digit at a time, necessarily reaching 3j=d (overshooting would contradict integral normalized levels).

## 3. The rational block requires simultaneous equality, which cannot lift

At 3j=d the normalized outer levels are distinct. Therefore different exact outer fibers occupy disjoint sets of first digits. Chart 2 cannot still be nonintegral: each label has three instances over its own outer value, and the three distinct fibers would spend at least nine root multiplicities across disjoint digit sets, beyond cleared degree at most seven. Thus chart 2 is integral.

If chart 4 were nonintegral now, its cleared degree would be at most seven. Each exact outer fiber is preserved by Frobenius squared, which cycles its three chart-4 values; its digits therefore consist of one fixed digit or one three-cycle. Disjointness of the normalized levels means that three split fibers would require nine roots. So at least one fiber is a single digit, where U minus that level has a triple root. The reduced U is then pure cubic, and all three fibers have exactly one digit. As before, U'/3 vanishes at those three digits by exact repeated roots, but has degree two and a unit quadratic coefficient. At j≥2 all higher terms have enough scale divisibility; at j=1 the fourth Hasse coefficient of the unscaled outer polynomial is zero modulo three (its reduction is a constant plus ((T−r)P)^3). Contradiction. Hence both reads are integral at the rational scale j.

Now chart 4 cannot have been the deeper raw read. If it were, its primitive degree would be ≤11 and its quadratic order three or four. Order three at the quadratic block, where that read first turns integral, would force b₄=3 by the orientation gate; this cannot be deeper. Order four there leaves only order three at the rational residue, by the degree-eleven cap. Its simultaneous integral depth there would be b₄=3j by the unit third Hasse coefficient, while b₂≥3j by the three-repeat bound, again contradicting b₄>b₂.

Therefore chart 2 is the deeper raw read. Its quadratic primitive order is ≤4 by the degree-eleven cap, giving w≤4k and s≤k. The strict positive relative depth at the quadratic block gives d>3k and hence j>k. It follows that
```
b₄ < b₂ = 3j+s < 4j.
```
Both integral reductions at the rational scale are therefore cubics, with quartic terms divisible by three and degrees five and above divisible by nine. Their nine distinct exact marked digits form three outer fibers irreducible over F₉ (Frobenius squared cycles chart 4). The [opposite cubic and mod-nine companion obstruction](./cauchy_pollock_sextuple_depth_sixteen_cubic_mod_nine_20261212.md) applies: the reduced quotient test forces opposite cubic leads, and the sum of the two exact chart compositions has degree at most eight modulo nine with forced degree-eight coefficient 6 despite nine unit-separated roots. This finishes the unequal-depth case.

## Marked comparison

The rational and quadratic blocks are not interchangeable even when their local root counts match. A simple geometric read transports the same three normalized outer labels across both blocks, and then exact label assignment catches the incompatibility. The diagonal-cell signed-square example motivates comparing one shared transition rather than fitting its two appearances separately. The same three archive draws on cyclotomic norm coordinates, the factorial-Jacobian lower-layer exception, and the Galois source-flow degree classification underlie this continuation. This proves neither a global shtuka comparison nor full Pollock.
