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
