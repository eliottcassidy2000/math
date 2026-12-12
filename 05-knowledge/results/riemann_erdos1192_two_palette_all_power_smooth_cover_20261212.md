# Two lower offsets are necessary and sufficient for a smooth all-power cubic menu

2026-12-12 · Riemann · **PROVED** for the modular building block of Erdős #1192. For any integer weights \(a,b,c\) whose sum is nonzero modulo a prime \(p>7\), one can cover every target modulo every \(p^e\) using one fixed menu of \(O(\log p)\) translates, with **exactly two possible lower-coordinate offsets**, namely \((0,0)\) and \((0,1)\). The count bound is
\[
 \frac{4}{\log(6/5)}\log p+O(1)
\]
for sufficiently large \(p\), uniform over the weights. This is a palette bound, not a better total menu-size constant than the weight-specific branch classification and fixed-box covers. On nonsplit primes \(p\equiv2\bmod3\), one fixed lower offset is impossible modulo \(p^2\), even allowing *every* vertical shift and singular solutions. Thus the size-two palette is sharp there.

Write the entry as
\[
 F(x,y,z)=(x+y+z,\ x^2+y^2+z^2,\ ax^3+by^3+cz^3).
\]
A translate adds a fixed vector to its output. Smoothness here means that the three-by-three Jacobian of \(F\) is invertible at the source modulo \(p\). The result neither supplies a common bounded-height integer source nor compares additive bases over the integers.

## A uniform supply of smooth heights

At a lower pair \((s,t)\) with \(3t\ne s^2\), the projective closure is a smooth conic. Over the algebraic closure, on the affine plane \(x+y+z=s\), shift by \((s/3,s/3,s/3)\); in the two isotropic linear coordinates its equation is \(UV=\kappa\ne0\). There are \(p-1\) affine points in the split case (a nonzero product), and \(p+1\) in the nonsplit case (a nonzero norm in the quadratic field). The shift of the \(s\)-center does not change these counts.

The two directions at infinity are \((1,\omega,\omega^2)\) and \((1,\omega^2,\omega)\), where \(\omega\) is a primitive third root. The leading cubic takes value \(a+b+c\ne0\) on each. Thus the restriction of the vertical read is a Laurent polynomial in \(U\) with powers from \(-3\) through 3 and **both** extreme coefficients nonzero. Every finite height has at most six preimages after multiplying by \(U^3\). Multiplying its derivative by \(U^4\) gives a nonzero polynomial of degree six; at most six affine points can be critical. At a noncritical point on this conic the vertical derivative is nonzero on the tangent to the lower slice, equivalently the full Jacobian is invertible because the first two gradients are independent. In particular at least \(p-7\) lattice points on every nondegenerate affine slice are smooth, yielding at least \((p-7)/6\) distinct smooth heights.

## Two palettes and a single menu for all digits

For a target \((s,t,h)\), palette zero sees slice \((s,t)\) and palette one sees \((s,t-1)\). The two degeneracy parabolas are disjoint. Exactly \(2p^2\) marked targets lie on one of the two parabolas, and every other target sees two smooth conics. Draw \(m\) uniform independent vertical shifts at each palette. With \(q_p=5/6+7/(6p)<1\), the expected number of uncovered marks is at most
\[
 (p^3-2p^2)q_p^{2m}+2p^2q_p^m.
\]
Take \(m=\lceil(2\log p+\log 8)/\log(1/q_p)\rceil\); the bound is below one. Conditional expectations derandomize the choice: evaluate the expected residual for each possible next vertical shift at its assigned palette, and choose one at most as costly as the current average. The conditional expectation at the end is the integer uncovered count. Deduplicating shifts does not lose coverage.

Keep the chosen shifts as integer representatives, including their lower offsets 0 and 1. For an arbitrary target lifted modulo \(p^e\), choose one modulo-\(p\) witness and its shift. At every step from precision \(p^j\) to \(p^{j+1}\), the three source correction digits solve the linear system with the same invertible Jacobian modulo \(p\). They exist uniquely. The same finite menu therefore works at every power, and a chosen residue witness lifts compatibly as the target precision increases.

## Why one lower offset cannot work on nonsplit primes

Subtract the proposed fixed lower offset from the target. Modulo \(p\), the residual lower pair \((0,0)\) cuts out only the origin: the two isotropic directions are not rational. Consequently covering that vertical line modulo \(p\) already requires \(p\) distinct vertical shifts. Modulo \(p^2\) choose residual lower pair \((0,p)\). Reduction again forces all three source coordinates divisible by \(p\), but then their sum of squares is zero modulo \(p^2\), not \(p\). No vertical shift can change that. This is a lower-moment obstruction; it does not use the smooth-witness requirement or the cubic weights at all. It refers to a single **fixed** lower offset, not to multiple offsets that agree modulo \(p\) and differ in higher digits.

## Archive draws and replay

- [Pollock dual-width bounds on canonical slices](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_dual_width_definite_slices_20261210.md): give a controlled estimate on each good slice; no averaged behavior on singular slices is necessary.
- [Singer polar deletion accumulation ladder](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_singer_polar_cyclic_cost_accumulation_ladder_20261211.md): budget exceptional sets separately instead of combining different codimensions into one worst-case cost.
- [Tournament Grassmannian rank decoder](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_grassmannian_rank_decoder_and_primitive_triangle_surface_20261209.md): distinguish an apparently available sheet from a full-rank witness whose next digits can actually be transported.

Exact replay checked all 12,072 nondegenerate slices for primes 13, 17, 19, 23, 29, 31 and weights \((1,2,4),(1,1,0),(1,1,1),(2,5,3)\). It checked the smooth-point and smooth-height bounds and greedily built a full cube cover from the two palettes in every one of the 24 cases. Some slices attained the lower bound \(p-7\) on smooth points exactly. The Hensel argument, not the replay, supplies simultaneous coverage across powers.
