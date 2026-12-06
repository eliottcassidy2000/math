# The 5–7 ghost, the Moore affine orbit, and the twenty-point Frobenius obstruction

## 1. Which equations actually force the match?

Write S(x)=oddpart(3x−1) on positive odds. In a two-cycle starting with x and valuation a, with return valuation b, substitution gives (9−2^(a+b))x=3+2^a. Positivity and a,b≥1 force a+b in {2,3}; sum 2 gives the fixed point 1 and sum 3 gives just 5→7→5 with valuations (1,2), or its rotation. The fact that 9−8=1 is exactly what makes this nontrivial pair integral without a remaining denominator.

In a diameter-two Moore graph of degree d, A²+A=(d−1)I+J, so the nonprincipal eigenvalue gap t satisfies t²=4d−3. Requiring the ordered pair (t,d) to be a nontrivial minus-Collatz two-cycle singles out (5,7): among the two rotations only this one satisfies the gap equation. This is the intersection of two laws, not the claim that the Moore bound by itself requires a ghost cycle. It recovers the [previous Moore-ghost calculation](../fermat_ghost_meetings_moore57_20261206/README.md) by reversing its direction. The other degrees in [Hoffman and Singleton](https://doi.org/10.1147/rd.45.0497) do not have to lie on the signed two-cycle.

## 2. The exact 27−20 intersection and its cutoff

For every odd u, the unhalved minus map satisfies
    3(4u−1)−1 = 4(3u−1).
Thus u and 4u−1 have the same next odd state. At u=7 the lift is 27, its companion raw output is 20, and the common next odd state is 5. The difference between lifted address and raw output is exactly u; no divisor was tuned after seeing the count.

For E=11.a3, the base count is 5 and the trace over F3 is −1. The cubic extension trace is (−1)^3−9(−1)=8, so #E(F27)=28−8=20. See [the curve](https://www.lmfdb.org/EllipticCurve/Q/11/a/3) and [previous trace and torsion calculations](../twenty_points_and_twenty_moves_20261206/README.md).

There are two independent rigidity tests. First, among all elliptic curves over F3, the coincidence at 27 forces the base trace t=−1: t³−9t−8=(t+1)(t²−t−8), whose other roots are not integers. Second, on this fixed curve, require the same type of synchronization at any field size q=3^r, i.e. q=4u−1 and #E(F_q)=3u−1 (even allowing u even). Then q≡3 mod 4 and the required trace is (q+5)/4. Hasse implies sqrt(q)≤4+sqrt(11), so only 3 and 27 are candidates; at 3 the actual count is 5 rather than 2. Hence the hit at 27 is unique in the *entire extension tower* for this readout. This is an inverse comparison between a linear defect and a square-root defect, not a bound on Collatz stopping times. Separately, the proper divisors of 20 sum to 22: this gives the different move 20→22=2·11, not another explanation of the Hasse trace and not a step of the ghost cycle.

## 3. F20 really acts regularly on twenty states inside the degree-seven graph

Use the [repo's affine Moore construction](../moore57_graph_spine_tiles_20261124/AFFINE.md), with 25 point vertices (x,y) and 25 line vertices (m,b) over F5. Point edges hold x fixed and step y by ±1. Line edges hold m fixed and step b by ±2. Cross edges are y=mx+b. Each vertex has two within-side and five cross neighbors. Two points of different x have exactly one shared line, and two lines of different slope have exactly one shared point. Within a fixed fiber the 5-cycle supplies the unique common neighbor when the vertices are nonadjacent. For a nonincident point and line, the residual y−mx−b is nonzero; ±1 gives a point intermediary and ±2 gives a line intermediary, exactly one of the two. Adjacent pairs have no common neighbor. This is the Moore identity on the literal 50-site graph.

The affine group a∈F5^×, c∈F5 acts by
    point: (x,y) → (ax+c,y)
    line:  (m,b) → (m/a,b−mc/a).
Both side cycles and all incidence edges are preserved. On the twenty lines m≠0 the action is regular: any given (m,b) goes to any (m',b') by the unique a=m/m', c=(b−b')/m'. The five horizontal lines are fixed; the points split into five 5-orbits indexed by y. The intercept set for m≠0 is the 5-letter affine action from geometric torsion, in the following precise coordinate: write x_0=−b/m, the line's zero crossing, so (m,x_0)→(m/a,ax_0+c). Keeping slope makes the action regular; forgetting it leaves the five-letter action with a stabilizer of order four. This connects the two older constructions without identifying their objects.

## 4. The Frobenius clock forbids that regular action on the curve states

A regular permutation group has exactly one move taking any given state to any other. To retain a clock as a symmetry *of the move system*, require the clock to normalize the regular group: conjugation may relabel moves but must stay inside it.

**Regular-move rigidity.** Let p>2^r be prime, r≥2, and let a clock on p·2^r states have p fixed states and p cycles of length M=2^r−1. Any regular group G normalized by that clock is abstractly C_p × C_2^r.

Proof. Choose a fixed state as origin, identify states with G, and let theta be the resulting automorphism of G. The unique Sylow p-group P is the fixed set: the fixed states form a subgroup of order p, and the number of Sylow p-groups divides 2^r and is 1 mod p. If a coset gP returns after d steps, theta^d(g)=g h with h in P; theta fixes P pointwise. Thus (theta^d)^p fixes g. Its order also divides M, coprime to p; hence theta^d fixes g. In particular every nonidentity coset has period M, so theta is transitive on all nonidentity elements of G/P. The quotient has order 2^r and nontrivial center. The transitivity forces it to be abelian, then forces every nonidentity element to have order two. The conjugation character G/P→Aut(P) is theta-invariant because theta fixes P pointwise. It is therefore constant on nonidentity elements; multiplying two distinct ones shows that this constant is the identity. P is central. A Sylow 2-group maps isomorphically onto G/P, so G is the asserted direct product.

For E(F27), base Frobenius pi fixes the five F3 points and cycles the rest in five 3-cycles (the rational 5-coordinate stays put and the three nonzero 2-torsion points rotate). The theorem with (p,r)=(5,2) shows that **every** regular move system respecting this clock has group type C5×C2²; point translation realizes it, since pi conjugates translation by U to translation by pi(U). An arbitrary regular F20 action can be put on the twenty states, as in the previous note, but none can preserve the base-Frobenius clock even up to relabeling moves. This is stronger than not being able to commute with Frobenius. The nonregular rational F20 with four 5-orbits and the geometric F20 on a different 5-line remain valid.

## 5. What to keep in a tournament metagraph

A count of states, a permutation character (fixed states per word), the subgroup of moves acting regularly, and the edge or word types preserved by conjugation are separate data. The same F20 can act on ten-site sheets in the [golden rails](../aliquot_reflection_six_golden_rails_20261206/README.md), on a regular twenty-site Moore orbit, and on five torsion labels. Conversely the twenty elliptic states cannot carry that regular group while respecting their clock.

There is an extra physical restriction in tournaments. A nonidentity involution cannot preserve a tournament: it swaps two vertices and reverses the arc between them. Allowing global converse gives at most one extra factor of two, since the orientation-preserving subgroup has odd order and index at most two. So F20 (order divisible by four) cannot act faithfully on a *single* tournament by automorphisms and anti-automorphisms. It can still relabel charts or move between different tournaments. Thus an exact metagraph annotation would preserve which moves are relabelings, which reverse all arcs, and which really change the tournament, as well as their return permutations. Merely matching orbit sizes or the 5↔7 integer labels cannot give such an identification.

Replay: `node replay.js` checks every Moore pair, all twenty affine permutations and their action law, the orbit partition, the elliptic trace calculation, and the three marked ghost arrows. The rigidity and Hasse cutoffs are proofs, not extrapolations from that replay.
