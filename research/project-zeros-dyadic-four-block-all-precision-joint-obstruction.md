# Joint four-block seam obstructions at every dyadic precision

Combine the [binary compatibility graph](./project-zeros-dyadic-seam-four-block-witness-random-graph.md) with the [single-generator prime-power spectrum](./cauchy-project-zeros-cyclic-prime-power-defect-spectrum.md). Let N=4k, E the edges on the unmarked vertices, M=2^a dividing |E|, W the zero-total module over Z/M and Q=W/<J>. For a fixed partition into k named four-blocks let K=C4^k act by independent quarter-turns. The number of quotient states whose fiber has a nontrivial translation from its stabilizer in K is exactly (except when M=2 and k is odd, when it is zero)

    2^k M^(2k²−2) E[2^(1−C)],

where C is the number of components of G(k,1−M^(-2)). This is the obstruction to a *joint set section*. It is not a sum of isolated-generator error counts.

## Proof

A nonzero return x -> x+cJ for an element of K requires every block to turn oddly: a block turned evenly has a fixed edge. Each block turned oddly has an edge orbit of length two on its diagonals, forcing c=M/2. All such elements are signed quarter-turn tuples. Up to simultaneous inversion there are 2^(k−1) candidates. By reflecting any reversed blocks we can count receipts under the all-forward tuple g.

A g receipt has one free start value per edge orbit. There are two orbits per block and four per cross-block pair, hence b=2k². An orbit of length four contributes 4u+6c=4u and an orbit of length two contributes 2v+c. Thus all start values satisfy one equation

    4 sum(four-orbit starts) + 2 sum(diagonal starts) + k c = 0 mod M.

Its image in the variable part is the even residues. The constant k c is even: this is automatic when M>=4, and for M=2 it requires k even. More generally for M=2 with k odd there are **no** obstructed states despite M dividing |E|, since k c is then odd. Exclude that case from the formula. Each g therefore witnesses exactly 2 M^(b−2) quotient states. Importantly, conditional on any choices of the cross-orbit starts, the internal starts have the same number of solutions (one diagonal variable supplies every even right side). Thus all cross words remain independent uniform even with the zero-total equation. Passing to quotient by the constant vector preserves every cross-period test.

On cross-block coordinates the word is x(i,j)=ic+f(j−i). A half-turn in only one block leaves it unchanged exactly when f has period dividing two, with probability M^(-2); a half-turn in both blocks leaves it unchanged automatically. The internal edges are unchanged by a half-turn, since 2c=0. Thus an additional sign reversal on a set of blocks preserves the same translation iff its membership is constant along the independent compatibility edges. This yields 2^(C−1) witnesses up to inversion. Multiply the number of witness receipts by their reciprocal multiplicity and average.

## The marked nine-vertex board

Here k=2 and M=4, giving **15,872 jointly obstructed classes** under the prescribed pair of independent quarter-turns. There are **15,360** with one witness up to inversion and **512** with two. Each of the two named signed tuples fixes 8,192 obstructed classes; they intersect in 512. At M=2 the corresponding union is 224. In both cases each individual coordinate quarter-turn has a fixed edge in the other block, so it has no obstruction at all by itself. More generally any subgroup supported on a proper coordinate subset admits an equivariant section, but the whole K fails whenever the displayed count is positive. This is a joint failure invisible to coordinate-wise gluing, not a claim that every cyclic subgroup test passes.

## Exact cost across the coordinate generators

Count a section failure once for each pair (quotient state, coordinate quarter-turn) where equivariance fails. The sharp minimum of this **sum**, over one section for all k generators, equals the obstruction count above, not k times it. On an obstructed quotient orbit choose a stabilizer element with nonzero translation; it is a product of the k coordinate turns or their inverses, each used once. Follow the resulting loop from each point of that orbit. At least one step must break equivariance, since the starting lift returns translated. Summing over all points gives at least the orbit size failures: an inverse step counts the same failures as the forward step under a translated starting point, and each axis occurred once.

For attainment, the stabilizer character has value c=M/2 exactly on its all-odd tuples and zero on the rest. Once one odd tuple lies in the stabilizer, composing with it shows that every zero-return stabilizer tuple is all-even (otherwise it produces a partially odd nonzero tuple, impossible by the fixed-edge test). Thus the character extends to all of K as c times parity on **any one chosen coordinate**. Given a base lift x0 over q0 define the lift at u q0 to be u x0 minus this extended character of u times J. It is well defined by character agreement on the stabilizer. It fails along exactly the chosen axis at every point of the orbit. On an unobstructed orbit use ordinary propagation with no correction. In particular at mod 4 on the marked nine-vertex board the optimal summed cost is 15,872, though the optimal cost for either generator separately is zero. This does not assert the optimal worst-generator cost with one common section.

## Forgetting the turn but keeping the partition

On each named four-block there are three possible cyclic quarter-turn subgroups. A single edge-state restriction cannot be translated by c under turns from two different such subgroups, at any of these precisions. Indeed two distinct quarter-turn subgroups map to distinct transpositions in S4/V4, so their generators generate a subgroup mapping onto S3. The square of either turn is a nonidentity element of V4, whose conjugates by that subgroup generate V4. Thus they generate S4 itself. If both turns translate the same restriction by c, this defines a nontrivial character S4 -> {0,c}. It must be sign; but a transposition fixes an edge, contradicting nonzero translation of that restriction. The argument is local to the six edges in the block and survives adding J to the whole state.

Consequently, when the four-block partition is named but the turns are not, the count is exactly 3^k times the prescribed-turn count. At k=2 this recovers Weil's 2,016 binary states and gives **142,848 at modulus four**, of which 138,240 have one witness up to inversion and 4,608 have two. Distinct four-block partitions can still yield the same state; neither count is the union over partitions.
