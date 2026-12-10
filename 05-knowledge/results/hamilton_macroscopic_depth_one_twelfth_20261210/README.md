# Exact macroscopic cycle splitting through depth q/12

The first macroscopic transition described by Euler (from depth fraction 1/6 down through 1/10) continues to an exact integer classification at **every** B≥q/12. The next two marked velocities are 2/5 and 3/7; below 1/10 the latter is essential even to the maximum count. The classification does not require primality or a limiting procedure.

## Exact finite cases

Use α=r/q, β=B/q, 0≤r≤q/2. We state the shallow cases β<α for β≥1/12; the deep regime has the existing exact formula. At α=1/3 or 1/2 the unmodified wrap suffices to make C=r. For other α the following list is disjoint and exhaustive.

| Condition | Maximum C | Bracketing integer types (winding,length) |
|---|---:|---|
| α<1/3, or α+β≥1/2 and α−β≤1/3 | r | (1,floor(q/r)) and (1,ceil(q/r)) |
| α>1/3 and α+β<1/2 | q−2r | (1,3),(2,5) if α≤2/5; (2,5),(3,7) otherwise |
| α<1/2 and 1/3<α−β≤2/5 | 3r−q | (2,5),(1,2) |
| α<1/2 and α−β>2/5 | 5r−2q | (3,7),(1,2) |

On reciprocal rays a single winding-one type suffices, and on any ray equal to a listed type its neighboring type can have multiplicity zero. If the types in a row are (w,l) and (u,v) in increasing velocity order, write (r,q)=k(w,l)+n(u,v). The minimum work among all maximum-cycle schedules is n(qu−rv), with k,n nonnegative integers. In the C=r row this simplifies to s(r−s) where s=q mod r. The [all-depth work certificate](https://github.com/eliottcassidy2000/math/blob/c0c4bf1f350d94be9b4be6cba82cf600f21af3ee/05-knowledge/results/hamilton_shallow_wrap_minimum_swap_work_20261210.md) proves optimality, and the balanced matching construction attains it in the available depth.

For example q=120,B=10,r=59 lies in the last row. Two seven-cycles of winding three and 53 two-cycles of winding one give exactly 55 cycles, costing 106 swaps. The functional 5w−2l certifies that more cycles are impossible.

## Why the three unexpected linear forms appear

Except between 1/3 and 1/2, the difference of adjacent reciprocal velocities at or below 1/2 is at most 1/12. Thus the easiest C=r construction uses winding one on each cycle and the two lengths bracketing q/r. In the problematic gap, at most one of the endpoint velocities can violate the cone conditions when β≥1/12.

When 1/2 is excluded by the upper edge, every cycle has l−2w≥1. Its equality velocities are w/(2w+1) for positive integers w. In this window α<5/12. The first three equality velocities 1/3,2/5,3/7 span the relevant range, and adjacent ones differ by at most 1/12, so a feasible pair brackets the wrap. When the lower edge excludes 1/3 but not 2/5, use the integer bound 3w−l≥1, with feasible equality velocities 2/5 and 1/2. When the lower edge also excludes 2/5, use 5w−2l≥1 and equality velocities 3/7 and 1/2. Here α>2/5+β≥29/60>3/7, and α−β≤5/12<3/7, so both are legal. In each case the two displayed types have determinant of absolute value one, hence their multiplicities are automatically integral. Evaluating the functional on (r,q) gives the row's maximum, with a physical witness from the two-lane theorem.

The threshold β=1/6 for C=r at every shallow wrap is sharp in the large-board sense. If β is below 1/6, choose α strictly between 1/3 and 1/2−β. Every winding-one cycle has length ≥3, so r such cycles would require more than q sites. If β≥1/6, all shallow wraps satisfy the reciprocal-bracketing case. More generally at any depth, when q/r is not integral, the necessary and sufficient C=r condition is that the cone include both reciprocal slopes of floor(q/r) and ceil(q/r). The allowed winding-one lengths form an interval of integers, so no more distant lengths can cure a missing bracket.

## An exact macroscopic deficit and its two breakpoints

Let B/q→β≥1/12 and sample the shorter wrap uniformly. The normalized count and work law is the pushforward of uniform α∈[0,1/2] by the finite formulas above on α>β, and by the deep formula on α≤β, ignoring finitely many boundary points. Thus even above the new threshold the result specifies work, not only count.

Relative to the hypothetical ideal C/q=α on the shallow piece, the limiting unconditioned mean count deficit contributed by that piece is
\[
5(1/6-\beta)_+^2+2(1/10-\beta)_+^2 .
\]
For the first low window integrate 3α−1 with density two, giving 3(1/6−β)². In the upper window the baseline defect is 1−2α, giving 2(1/6−β)². Its terminal subsection α>2/5+β adds another copy of 1−2α, giving 2(1/10−β)². Thus the change of physical cycle type at 1/10 affects a macroscopic average only at quadratic order, but it is visible in the exact work and count before averaging.

The replay compares the table with 2,135 direct winding dynamic programs through q=42, plus three larger samples in the new terminal branch (q=84,120,156). The theorem additionally gives actual matching schedules by the earlier balanced routing.


## No depth threshold is needed for the algorithm: stop Stern–Brocot at the first legal pair

The whole shallow sail search has a simpler equivalent. Start with the Farey neighbors 0/1,1/1 around r/q. Perform the usual Stern–Brocot search toward r/q, replacing the endpoint on the mediant's side. **Stop at the first pair of neighboring endpoints both inside [α−β,α+β].** Their winding/length vectors a,b are the supporting types and give the exact count and minimum work. If the mediant is exactly r/q before both endpoints become legal, use the ordinary wrap, which is optimal and costs zero swaps.

Indeed, at the first legal pair the last replaced endpoint was outside the cone. The difference of the new endpoint and the unchanged one is exactly that rejected endpoint as an integer vector (up to sign), since the new endpoint is their mediant. The two new vectors are a lattice basis. If an allowed vector had basis coefficients with sum ≤0, then either both coefficients would be nonpositive, or one could add a nonnegative multiple of one legal endpoint to bring a nonzero multiple of the rejected difference into the cone. The first is impossible for positive length and the second contradicts rejection. Thus coefficient sum is at least one, the exact supporting condition. If the mediant hits the target early and exactly one old endpoint was legal, the target type and that endpoint similarly form an exposed pair, because their difference is the rejected sibling. If neither old endpoint was legal, the whole cone lies strictly between the old Farey neighbors, so every possible type has length at least the sum of their denominators, namely the target's reduced denominator. Rotation attains that bound.

Consequently for **every** fixed positive macroscopic β the full joint count/work law is the pushforward of uniform shorter-wrap fraction α, using this stopped mediant rule on α>β and the existing formula on α≤β. For almost every α, no rational endpoint equals α or α±β. The finite stopped word is then locally constant in (α,β), and nearby finite boards implement the same pair; the limit follows by coupling the discrete uniform wrap to its uniform real coordinate. This avoids any finite or global enumeration of allowed cycle types even below q/12. The cases above are the first few stopping charts evaluated explicitly. The replay includes 1,014 additional comparisons between the Stern–Brocot stopping rule and the winding dynamic program.
