# Exact one-scratch in-place linear realization and tournament source discriminator (rotation 41/223)
Inspiration [000015 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000015-processor-model), at level of parallel assignment vs staged semantics. Standalone linear-register model, not machine-code or cryptographic implementation.

Let A be n×n over F_q, input x in n named registers. In a chosen order replace each x_i by final y_i=(Ax)_i, without changing already finalized outputs or not-yet-selected inputs. Scratch may be updated each stage; arbitrary linear assignments on scratch plus current target permitted. At stage boundary S physical nonscratch registers hold y_S,x_(V−S). Exact minimum fixed-order scratch count:
 max_prefix_S [rank A[:,S]−rank A[S,S]].
EVERY square matrix admits some order requiring at most ONE temporary scalar. Tournament adjacency A over ANY field has zero scratch order iff tournament has a dominating source.

## Fixed-order proof
Known linear forms have rank |V−S|+rank A[S,S]; known plus every needed final output has rank |V−S|+rank A[:,S]. Difference d_S is missing information. Even arbitrary nonlinear q-ary scratch needs d_S symbols: each known fiber has q^d_S possible future-output vectors. For sufficiency store a complement basis of known forms in span(known,all outputs), padded to largest d. At next stage both new output and new complement are linear combinations of old state. Arbitrary linear maps on writable block (scratch and selected register), with fixed outside scalar inputs, can be implemented by elementary invertible row operations, zero writes and additions from fixed registers without extra slots: factor block matrix into invertible transformations around a diagonal of ones and zeros, then add external forms. Target register may be rewritten during its own stage. For infinite fields lower bound is for linear scratch.

## Reverse peeling
Start S=V,d=0. B=A[:,S], C=A[S,S]. If C singular choose a redundant row i (some nonzero row dependence contains i), remove it then column i. Removing row has no effect on rank even after restricting remaining columns. If removing column i drops rank C it must also drop rank B (any column relation in B descends to C). Thus d cannot increase. If C invertible, B has full column rank, removal of column drops exactly1, removal of matching row and column loses at most2 in C, so d becomes at most1. Inductively reverse-peel and reverse the order.

## Tournament source law
At first singleton zero diagonal gives d=0 iff column i is identically zero, i.e. dominating source. Conversely keep source to end of reverse peeling. Every C containing it has zero source column and hence is singular; while |S|≥2 its source row is nonzero since all its outward edges equal1. Any row dependence therefore involves some OTHER row, which can be peeled preserving d=0. At n≥2 unique source if any, giving exactly n·2^C(n−1,2) labeled tournaments and probability n/2^(n−1). This is a matrix-action dictionary, not all matrix invariants.

Exact checks: subset-width dynamic programming all 66066 binary matrices orders1..4, widths≤1. 1098 tournaments orders2..5 verified iff source. Zero counts [[2,2],[3,6],[4,32],[5,320]]. All tournament width histograms through6: [{"n":2,"h":{"0":2}},{"n":3,"h":{"0":6,"1":2}},{"n":4,"h":{"0":32,"1":32}},{"n":5,"h":{"0":320,"1":704}},{"n":6,"h":{"0":6144,"1":26624}}].

Three archive roots:
[Diagonal radix spectral return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/matrix-product-spectrum-diagonal-radix-return.md): named route/cycle output; here retain old/new coordinate status.
[Binary matrix rank optimal surrogate rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/binary-matrix-rank-optimal-surrogate-rigidity.md): rank controls geometric distortion, rank difference here controls exact lost information.
[Ordered tournament deletion parity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-tournament-deletion-parity-and-scalar-extension-star.md): deleting a named vertex is ordered, not unmarked deck invariant.
Peer [ordered cycle membership width](https://github.com/eliottcassidy2000/math/commit/4d02b8adf68667447bde8f8067f44096f8939679) computes fixed-graph prefix information; here free order and reverse peeling guarantee one spare for every linear map. No claim about finite-group halting or Collatz.
