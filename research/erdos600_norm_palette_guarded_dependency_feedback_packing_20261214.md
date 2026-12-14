# Guarded norm-clique dependencies are exactly feedback-arc packings

[Euler’s finite-field cycle guard](https://github.com/eliottcassidy2000/each-problem/blob/87dd3076afddbd574ec40985a15029fed3e9ddb3/erdos-600/norm-clique-polynomial-dependency-and-finite-field-guards.md) kills one arrow of a cyclic dependency for each guard value. Here is an exact structural classification for an arbitrary prescribed dependency digraph, using one visible guard and marks that are linear in the active labels.

Let F_q be the vertical alphabet. Use active coordinates z₁,...,z_k and a guard y with constant horizontal mark. Allow the active horizontal marks

    h_i(z,y) = a_i(y) + Σ_(j≠i) f_(ij)(y) z_j,

with vector-valued coefficients permitted. Prescribe a loopless union dependency digraph D: an arc i→j is present if the corresponding coefficient is nonzero for some y. Suppose each component of each coefficient has degree at most d<q. Then this model produces a full norm-palette clique with prescribed D **if and only if** there are q feedback arc sets of D (one per y), possibly with repetitions, such that no arc belongs to more than d sets.

A feedback arc set is just a set of arrows whose deletion leaves an acyclic digraph. To prove necessity, freeze y. The [separable-mark theorem](https://github.com/eliottcassidy2000/math/blob/cf3394e0dd1a09478e7a1adb7958e662f244a444/research/erdos600_norm_palette_universal_preference_grid_fixed_points_20261214.md) says that the currently live dependency graph must be acyclic: a shortest cycle violates the pair test. The missing arrows form a feedback arc set. For each prescribed arrow some coefficient component is a nonzero polynomial, and it vanishes at no more than d values; simultaneous vector vanishing can only reduce that count. This is exactly the edge-capacity bound.

Conversely, given feedback sets F_r for r∈F_q, take scalar coefficient

    f_e(y) = ∏_(r:e∈F_r) (y−r)

in one horizontal component, and zero second component. Each coefficient is nonzero at some field value since d<q. At given y precisely the feedback set F_y is disabled, so the fixed-y palette passes the pair test. Words with different y use the guard coordinate as the witness. This proves sufficiency without assuming a fixed global order of the live coordinates.

## Consequences and exact bounds

- For d=1, the maximum number of guard values supportable by D is its maximum number of pairwise edge-disjoint feedback arc sets. Equivalently one may color each arrow with at most one field value so that every directed cycle contains every color. The source q-cycle guard is the single-cycle equality case.
- For a single directed cycle of length ℓ, the least d is ceil(q/ℓ). The condition is necessary since each guard value needs one disabled arrow; it is sufficient by partitioning the q guard values among the ℓ arrows as evenly as possible. More generally edge-disjoint directed cycles with no other cycle constraints are governed by their shortest cycle.
- Every loopless D can be realized with d=ceil(q/2) (q≥2). Fix a total order of its vertices. The forward arrows and backward arrows are two disjoint feedback arc sets, since either orientation class alone is a DAG. Split the field values into two nearly equal piles and repeat the corresponding set on each pile. If D contains a directed two-cycle this degree is necessary: all q values must disable one of its two arrows, each of which can vanish at at most d values. Thus the universal one-guard degree threshold is sharp.
- For fixed cyclic D, consider the minimum possible maximum edge load θ over probability distributions on its finite family of feedback arc sets, where edge load is its inclusion probability. The optimal degree has d/q≥θ. Conversely round q times the probabilities to integers assigning q sets in total; every edge load increases by at most the number of sets in the finite support, an error independent of q. Thus d/q→θ along field sizes q→∞. For a DAG take empty feedback sets and θ=0. The two-order construction gives θ≤1/2, so the degrees in these approximations are <q for large q.

This converts polynomial guarding into an exact congestion problem: one live DAG per guard value, with root capacity on each prescribed arrow. It does not classify multiple hidden guards or arbitrary nonlinear interactions among active labels, and it is a statement about the auxiliary norm-palette host, not the extremal Erdős #600 gap.
