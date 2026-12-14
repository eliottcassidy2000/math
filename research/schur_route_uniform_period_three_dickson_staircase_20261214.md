# Uniform period three for the optimal Schur defect on fixed prime support

Fix finitely many odd primes S of odd doubling order, and let a be the vector of nonnegative exponents in g=∏p^a_p. Write O(a) for the number of nonzero odd doubling orbits and ν(a) for the maximum number of disjoint Schur triples. The defect is D(a)=O(a)−3ν(a).

**Theorem.** For each p∈S there is a threshold N_p depending only on S such that D(a+3e_p)=D(a) whenever a_p≥N_p, regardless of all the other exponents. Thus the entire defect function is determined by a finite table, with each sufficiently large coordinate retaining only its residue modulo three. The period divides three; it need not have least period three. As a formal power series, ∑_a D(a)∏x_p^a_p is rational with denominator dividing ∏_(p∈S)(1−x_p³). The proof does not bound the stabilization thresholds numerically.

The [fixed-support strip theorem](https://github.com/eliottcassidy2000/math/commit/65338dc8fb711e5d4be4e2e502106f2bf8d331ec) gives an explicit reduction for *certifying sharpness*; the [joint antichain argument](https://github.com/eliottcassidy2000/math/commit/7220e3f629700a7e0deb3d227daab0e2f3663279) gives eventual stability on the longer strip progressions. Ramanujan suggested using two adjacent legal spacings to remove the extraneous period. We use the [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) distinction between a stabilized vertical phase and the untouched coordinates.

## Any spacing at least the phase depth works

Keep the strip theorem's depth T_p=s_p+max_(q≠p)v_p(ord_q(2)), with s_p the first valuation of 2^ord_p(2)−1. At a_p≥T_p−1 append 3r layers in the p direction, where r≥T_p. Split them into triples of levels J,J+r,J+2r for J=a_p+1,…,a_p+r. Each level is stable at p^T_p for a fixed choice of other additive-order coordinates. Within each fiber over the other orbit, the upper levels have the same number of opposite pairs, and together supply one pair per lower orbit. The additive difference from upper to lower is divisible by p^r and hence by p^T_p, so the chosen opposite-orbit relation still holds. This tiles all appended layers. Embedding an optimal packing on the preceding board gives, uniformly in other exponents,

    D(a+3r e_p) ≤ D(a),  r≥T_p,  a_p≥T_p−1.

In particular this is true for r=T_p and T_p+1.

## The finite staircase, then a cyclic chain

Partition each coordinate into its individual small values (<T_p−1) and its 3T_p residue progressions above the stable threshold. On each product cell D is a nonnegative integer function that is coordinatewise nonincreasing in the progression indices. It is bounded above by its value at the cell's least point. For every integer h below that bound, the set of indices with D≤h is an upset. By [Dickson's lemma](https://arxiv.org/abs/math/9909168) it is the union of finitely many principal upsets. Equivalently, an infinite sequence in a finite product of natural numbers has an infinite coordinatewise nondecreasing subsequence, obtained one coordinate at a time by taking constant or increasing subsequences. Thus no minimal antichain is infinite.

Take a coordinate cutoff above the corresponding coordinates of all these minimal generators, over the finitely many cells and h. In each original exponent this supplies an N_p beyond which D(a+3T_p e_p)=D(a) uniformly in the other exponents; zero or empty sublevel sets require no generators.

Now fix the other coordinates and take a_p≥N_p (increase N_p to the stable threshold if necessary). For e=e_p, the long-period equality at a+3e and the r=T_p+1 inequality at a give

    D(a+3e) = D(a+3(T_p+1)e) ≤ D(a).

Repeat in steps of three. The chain closes after T_p steps because D(a+3T_p e)=D(a); every inequality is equality. Thus D is uniformly 3-periodic beyond N_p. The same argument works one coordinate at a time, with the cutoff already uniform. Partition each coordinate into finitely many singleton values and three geometric tails of step three. Summing D over these product cells proves the generating-series statement.

## Scope

This is about the optimizer **among Schur triples of odd orbits**, not every conceivable short-hop route construction. It does not assert that the eventual defect is always the cardinality remainder. The strip proof gives a finite explicit box that can certify universal sharpness; the antichain cutoff here determines the whole optimal defect function in principle but gives no stopping certificate for discovering the last generator. There is no new absolute-shtuka or Erdős resolution.
