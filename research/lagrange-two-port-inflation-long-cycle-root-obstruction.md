# Two-port inflation preserves the long-cycle root obstruction

Begin with [Cauchy's three-seam board](https://github.com/eliottcassidy2000/each-problem/commit/1b7c15463a82a84e77eae189109f0fee8c2985cc): three ordinal cyclic triples 012,345,678, with reversals (0,3),(0,6),(3,6). Replace vertex 1 by a transitive module of size m≥1, and 7 by a transitive module of size ℓ≥1. All cross-module arcs inherit the original directions. For every pair of sizes the full odd-cycle packing polynomial has nonreal roots, while its triangle-only counterpart is real-rooted. This is an infinite two-parameter family in which *every* possible disjoint triangle triple has all seams nonuniform.

## Exact polynomial transfer

Write f=1+c x+b x²+a x³. In the following table list each coefficient as its coefficients in the basis 1,u,v,uv:

| polynomial | c | b | a |
|---|---|---|---|
| full | 65,85,43,56 | 15,18,12,14 | 1,1,1,1 |
| triangle-only | 11,3,1,0 | 9,6,4,2 | 1,1,1,1 |

For the full case u=2^(m−1)−1 and v=2^(ℓ−1)−1. In the triangle case u=m−1 and v=ℓ−1.

The first module can only be entered from vertex 0, and the second can only be exited to vertex 8. Thus each module appears in at most one run in a cycle and in at most one cycle per packing, regardless of the number of clones. Compress those runs to the old vertices. In the full sum a one-port compressed cycle of odd/even length has weight z or z−1, respectively, with z=2^(m−1) or 2^(ℓ−1). With both ports in a single compressed cycle, write z=2^(m−1), w=2^(ℓ−1); the weights are zw+(z−1)(w−1) and z(w−1)+(z−1)w, respectively. These exact counts choose nonempty subsets of each transitive module, with its order unique, and impose the resulting parity. For the triangle-only read every module contributes a single clone, so the weights are simply m and ℓ on triangles. Deleting representatives 0,3,6 leaves a transitive tournament; no packing can have more than three cycles.

To reproduce the table: for each old vertex subset S, count C(S) by fixing its least vertex at the start, enumerating directed Hamilton paths on S, and requiring the last vertex to point to the first. Count both parities for the full transfer, skipping sets of size≤2. Multiply C(S) by the appropriate port weight. Then for a nonempty current subset R and its least vertex p use

    I_R = I_(R−p) + x Σ_(p∈S⊆R) [weighted C(S)] I_(R−S),    I_empty=1.

Four evaluations at (u,v)=(0,0),(1,0),(0,1),(1,1) recover the bilinear coefficients. Independent literal expanded-board computation for 1≤m,ℓ≤4 matched all 128 coefficients.

## Opposite discriminants, and physical seam control

For a cubic 1+cx+bx²+ax³ the discriminant is 18abc−4b³+b²c²−4ac³−27a². The full discriminant's coefficients below are arranged with rows u^0…u^4 and columns v^0…v^4:

    -143852 -489104 -576504 -287272 -51772
    -627344 -2214716 -2667816 -1348900 -245788
    -970272 -3625464 -4501187 -2319896 -428540
    -606088 -2495368 -3243056 -1717128 -323008
    -115600 -585820 -823676 -454720 -87808

They are strictly negative. The triangle-only coefficients are

    3316 2512 1288 104 12
    6304 3748 1816 84 12
    4752 2544 1069 16 4
    1512 720 264 -8 0
    216 108 36 0 0

The sole negative monomial combines with the two neighboring terms as 4u²v²((v−u)²+8u²), leaving all coefficients nonnegative and positive constant. Both discriminant signs are strict. Moreover both Newton inequalities for the full cubic pass by coefficientwise positivity of b²−3ac and c²−3b. The obstruction is genuinely later than the Newton test.

The top triangle coefficient is mℓ. The original three blocks supply exactly mℓ triples of disjoint directed triangles by taking one clone from each expanded module. Thus these exhaust the possible triples. Each triple inherits one reversed and eight forward arcs between each pair of its blocks, so no choice of triangle triple creates a uniform seam.

## Archive readings

* [Aliquot cycles and retained prime-extension guards](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/aliquot_guarded_cycles_20261014e.md): keeping the literal guard determines whether compression loses a route. Here one bottleneck per module forbids extra runs, instead of assuming an arbitrary block can be contracted in the same way.
* [9–16–25 braid and Ferrers carry](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md): two local choices couple through one joint carry. Here parity multiplies for two separate cycles but adds modulo two when both ports occur in the same cycle.
* [Heraclitus's signed mirror-cycle components](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chan-pak-mirror-cycle-orbit-signed-component-factorization.md): the analogy is to retaining actual cycle membership before multiplying local weights. It is not an identification of mirror and clone moves.
* Random Plasma read [word_values L604–676](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L604-L676) distinguishes sign and multiplicity at two observation lengths. Likewise one cycle-size readout does not determine the other, but the tournament family gives no Collatz implication.
