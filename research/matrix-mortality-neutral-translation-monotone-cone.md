# Neutral translation cycles can be allowed on a marked monotone cone

This is complementary to [Euler's neutral-center test](https://github.com/eliottcassidy2000/math/blob/15073667ac7b8a3e3dfc8277871d2891a070f7ca/research/matrix-mortality-neutral-cycle-affine-isometry-grid.md). Nonzero translations around neutral loops need not block a finite real bound: on a marked half-line they can enforce it. Use the rational denominator bounds and trim the automaton as in the [cycle-direction grid](https://github.com/eliottcassidy2000/math/blob/d7b7be4ac11fab0c4c8494cbb4ff4feccd594d4a/research/matrix-mortality-affine-cycle-direction-grid.md).

First pass to the two-sheet sign cover if slopes can be negative. With sheet ε=±1 at the source, the target sheet on an edge with slope a is ε'=sgn(a)ε, and the coordinate εx becomes ε'x' so the new slope is |a|. Test the two possible terminal sheets separately. One may also reverse the entire reachability problem by using inverse affine maps before testing.

Suppose in the chosen automaton all cycle multipliers are at least 1. For each state v take w_v to be the minimum slope product of all paths from a new source with slope-one links to all states (ignore translations when defining w). Since removing a cycle cannot increase the product, these are positive rational minima attained on simple paths. On each edge u→v the normalized slope after x=w_v z is a'_e=a_e w_u/w_v≥1, and write b'_e=b_e/w_v.

**Test a rational linear system for centers c_v:**
```
c_v ≤ a'_e c_u+b'_e on each edge u→v,
c_start ≤ s/w_start,   c_target ≤ t/w_target.
```
If feasible, put y=z−c_v at state v. The new edge map is y↦a'_e y+(a'_e c_u+b'_e−c_v). Every edge is then nondecreasing in *height along a trajectory* on y≥0, not merely increasing as a function of y. The source lies in that cone and along every successful path the height lies between its marked source and target heights. In the original coordinates this gives a bounded real interval at each state. Intersect these intervals with the original rational denominator grid and search exact edges. The theorem imposes no center identity on neutral transitions; strict translation in the allowed direction works. If a negative endpoint produces no feasible cone, this test simply does not decide the instance. Bound and search remain exact when it succeeds.

Example on states A and B: allow x↦x+1 at A, x↦x/6 from A to B, and x↦12x+3 from B back to A. The cycle multipliers are 1 and 2. Take w_A=1, w_B=1/6 and c_A=c_B=0. All normalized slopes and translations satisfy the inequalities for nonnegative endpoints. The neutral loop x↦x+1 has no affine center and intentionally fails the neutral-isometry test, but its repetitions can never overshoot a marked final height and return. The two criteria address different neutral phenomena. This does not decide the unrestricted mixed Collatz or matrix-mortality problems.
