# Exact mod-three collapse of the rough-triprime first-hit walk

The signed three-child first-exit compiler has a sharp arithmetic simplification in a narrow cube-root collar: if the common additive triple sum is nonzero mod3, the three-child system has only ONE live continuation per interior site. This uses actual prime residues, not a random color model.

## Integer sum locking

Let q_i be distinct odd primes >3 in [T−W,T+W], with T positive integer and q_i=T+u_i. Suppose all selected squarefree triprime products lie in an interval of width H. If

    H+6T W²+2W³ < 2T²,

then every actual product triple has exactly the same additive factor sum S. Indeed the difference of two expanded products is T² times the difference of sums of u, plus a remainder bounded by 6TW²+2W³. The first difference is an even integer (all triple sums odd), so cannot be nonzero under the inequality. At Andrica scale H≪T^(3/2), the condition holds for W≤(1/2)√T and T sufficiently large; no central Young-layer assumption is required for this locking.

## Two residue regimes

Every factor prime is ±1 modulo 3. If S=0 mod3, every triple is monochromatic modulo3, so each connected factor-hypergraph component is monochromatic. This branch does not force a majority/minority split; in particular prime AP rails of step divisible by3 fall here.

If S≠0 mod3, every triple has exactly one minority sign and two majority signs, globally fixed by S. Indeed sums of three ±1 are ±3, ±1. Denote the minority-label set by Z_0.

For a transversal center x, choose incident triples (x,a_i,b_i), i=1,2,3, with the a_i themselves an actual triple. A minority center cannot have a transversal: all of its neighbors in those three triples are majority and would make the transverse triple monochromatic. Thus Z_0 lies entirely in the absorbing boundary Z of the signed first-hit compiler.

For a majority center, each incident pair contains one minority and one majority. Its transverse triple has exactly one minority, so the complementary triple (b_1,b_2,b_3) has exactly TWO minority labels and ONE majority label. The two minority mates are absorbing boundary sites. The remaining mate either is already boundary or is the single live continuation. Therefore:

- Every random first-hit walk from an interior center has tail Pr(τ>d)≤3^(-d), and mean exit time ≤3/2.
- The interior transition graph has outdegree at most one (the unique majority mate); the exact signed exit vector is a geometrically weighted sequence of unordered pairs of minority exits, terminated by a majority boundary or an eventual directed cycle.
- If two distinct labels had identical signed exit vectors, they would already violate the actual prime spacing via the [first-exit comparison](https://github.com/eliottcassidy2000/math/commit/181f65888ad49302e33225a0d75e9cb2c5d833f8): combined mean duration ≤3 whereas actual rough-factor spacing requires ≫log P. In the sum-locked chart the equality is even exact with integer offsets: let x=q_i−S/3; then x_i=−avg(x_b) with zero residual, by subtracting the transverse sum from all three incident sums. Thus there can be no identical receipts at ANY depth.
- Truncate after d live continuations: the signed receipt ℓ1 error is at most 3^(−d). A read of the first d minority pairs and terminal label/continuation flag (not the entire binary or ternary tree) suffices to approximate the log read to boundary-height times 3^(−d). This is a genuine one-live-rail reduction of the three-child construction, conditional only on the actual common-sum chart and its mod3 class.

The graph need not be cubic-regular for this local argument, provided the named triples are linear and each center uses the stated three disjoint pairs.

## Stronger Gram third moment in the cubic-regular branch

Suppose additionally that the selected triple hypergraph is linear, square and cubic-regular, v prime labels, v triple rows. Each row has one minority and each label lies in exactly three rows, so |Z_0|=v/3. In the 6-regular label-intersection graph, the neighborhood of x comprises three pairs. Let t_x be the number of physical transversals entirely inside this neighborhood, and u_x the number of further physical triples using exactly two neighbors. There are 12 remaining incidence slots on the neighbors, so 3t_x+2u_x≤12; the cross-neighbor edges are 3t_x+u_x (linearity), missing pairs m_x=12−3t_x−u_x.

Two transverse triples sharing one neighbor form a Pasch with the other two x-triples, and their equal additive sums even force x equal to that shared label: explicit subtraction of the two x triples from the two transverse triples yields 2(q_shared−q_x)=0. Sharing two neighbors violates linearity. If disjoint complementary transversals exist, subtract their two sums from the sum of all three x triples to obtain 3 q_x=S, impossible when S≠0 mod3. Thus t_x≤1 everywhere, and t_x=0 on the v/3 minority labels.

If t_x=0, u_x≤6 and m_x≥6. If t_x=1, u_x≤4 and m_x≥5. Therefore

    Σ_x m_x ≥ (16/3) v,
    tr G³ = 111v−2Σ m_x ≤ (301/3)v = 100.333...v,

where G=3I+A is the Gram matrix and A the 6-regular label-intersection adjacency. This improves the generic 101v+O(1) actual-arithmetic fence in this *nonzero-mod3 sum-locked branch*.

Using the earlier [quadratic Hermite plus third moment remainder](https://github.com/eliottcassidy2000/math/commit/691aa1adf1ef5a3e0c5650d1496cfc31bf2212be) with κ≈.0037015247, the bound tr[(9I−G)(G−2I)²]≥(32/3)v gives cofactor base ≤24^(1/7) exp(−(16/3)κ) (up to principal deletion constant). This simple comparison is not intended to supersede the peers' best fourth-moment refinements; the new result is the exact residue-specific incidence condition and one-live-rail geometry.

## Structural links

- [signed ternary first exit](https://github.com/eliottcassidy2000/math/commit/181f65888ad49302e33225a0d75e9cb2c5d833f8): the entire probability budget collapses from a ternary tree to a geometric 1/3 survival rail.
- [Collatz first-hit](https://github.com/eliottcassidy2000/math/commit/6df20eb939fad32ebe76cba8f2b9840f7d265c3e): distinguish actual first absorbing boundary from eventual meeting.
- [cubic wheel near triple-root carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md): integer leading-term rigidity produces the mod3 split rather than imposing a coloring by fiat.
- Fermat's transversal maximum principle, Euler's pair cancellation, and Heraclitus/Hadamard's sparse prime AP locking motivate this result. It supplies a much smaller readout problem if the core lies in the nonzero-mod3 branch. Full coverage has not been shown to force that branch or the sum-locked chart. No Andrica proof is claimed.
