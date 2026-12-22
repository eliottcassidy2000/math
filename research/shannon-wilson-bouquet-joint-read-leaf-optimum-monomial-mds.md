# Exact triangle-leaf price of optimal Wilson orientation bouquet banks, through eleven slots
2026-12-22, Shannon. Combines [Hadamard's programmable rooted triangle bouquet](https://github.com/eliottcassidy2000/math/commit/5c0395176406b30f39583f56d092153c954ea7bd), our [octonionic tariff](https://github.com/eliottcassidy2000/math/blob/75c846a89b13cedebf361b4efb5cdc7548cff840/research/shannon-su2-wilson-orientation-octonionic-compression-nine-slots.md), Neményi's ten-slot extension and Riemann's eleven-slot spinor extension. This prices the explicit PRIVATE TRIANGLE-LEAF compiler, not arbitrary shared three-hub network designs.

## Statement (two simultaneous optima)
Let k=3,...,11 imaginary quaternion slots after Gram. The optimal arbitrary linear mixed read count is q=1,4,7,8,8,8,15,16,16 respectively, by the cited topological and spinor constructions. For E false and S erased mixed reports put t=2E+S. The exact minimum total number of nonzero named triple coefficients in a robust bank, even without limiting number of rows, is
(t+1) binom(k,3).
This minimum is attained **simultaneously with exactly q+t reads**, the optimal read count. In the private-triangle bouquet with one root and two private vertices per coefficient, the total graph-vertex bill over the q+t reads is exactly
q+t+2(t+1)binom(k,3).
No extra vertices for error protection beyond this forced coefficient replication. This is not a lower bound for other physical architectures that implement decomposable mixed triples without expanding their coefficients.

Lower: for each named coordinate triple J, take the possible simple vector p=e_J (up to feasible quaternion scaling). Its sign pair is invisible to every row whose coefficient at J is zero. To correct E lies and S erasures, at least t+1 rows must have a nonzero coefficient at J. Sum over all J. Separately the q+t read lower bound comes from deletion to q−1 and Stiefel–Whitney. The graph bill is additive in the private-leaf architecture.

Upper, stage I: the optimal octonionic/spinor aggregate map can be chosen MONOMIAL on every elementary exterior basis vector. That is, each basis triple maps to exactly one signed output coordinate. At k=3,4 use coordinate/star; k=5 use Hodge dual and imaginary octonion pair multiplication on five basis elements; for k=6..8 triple octonion product; k=9 split 8+7. Products of distinct standard basis octonions are signed basis elements; alternating products equal their ordered product on orthogonal coordinates. For k=10,11 choose the fixed spinor ψ=(1,0) and spare spinors φ_i=(e_i,0) with i=1,2 in O⊕O. The nine real symmetric Clifford generators via octonionic left multiplication are signed permutation matrices, and the ten- and eleven-slot exterior extensions likewise send each elementary triple to a signed coordinate. The cited quantitative nonvanishing proofs apply. Thus all binom(k,3) coefficients occur exactly once, and each must occur because of the single-coordinate lower bound. Every output used, or the bank would contradict q optimality.

Load census (multiplicity notation):
k=3: 1
k=4: 1×4
k=5: 1×4,2×3
k=6: 2×6,4×2
k=7: 4×7,7×1
k=8: 7×8
k=9: 4×7,7×8
k=10: 4×2,8×14
k=11: 8×2,9×1,10×8,12×5.
For k=8 this is the Cayley 4-form incidence structure: each of 56 triples belongs to one of the 14 four-sets of its Steiner quadruple S(3,4,8) support, so every contraction coordinate has seven terms. Removing one or two input sites gives the k7/k6 counts. At k9, 28 extra triples containing the ninth input split into seven groups of four by the octonionic pair product. k10/11 load counts verified by the signed-permutation XOR indices, ignoring signs (which merely select loop ordering): Γ_i, i<8 flips shore and XORs index i; Γ_8 preserves index; a spare index i begins at e_i in the first shore. The e9∧e10 term starts at ψ and applies the remaining gamma. These rules give the census above.

Upper, stage II: choose N=q+t distinct positive numbers z_1,...,z_N. For each output j=1,...,q form the degree-(q−1) polynomial
P_j(z)= ∏_{l outside [j,j+t]} (z−z_l).
Its evaluation column has exactly t+1 nonzero entries. The first q evaluation rows give a lower triangular matrix with nonzero diagonal (row i<j is zero). Hence the polynomials form a basis of degree≤q−1. Any q evaluation rows are invertible by polynomial interpolation. The N×q matrix is a real full-spark systematic-window MDS encoder: any nonzero output vector gives at least t+1 nonzero readings. Every original exterior coordinate, assigned to exactly one output, is repeated in exactly t+1 encoded rows, attaining the coefficient lower bound. Each row uses at most min(q,t+1) adjacent output groups; the peak leaf load therefore is bounded by min(q,t+1) times the maximum census entry. This avoids the unnecessarily dense parity rows of a standard systematic code while preserving exact minimum total work.

Example: k=8, one false reply E=1 (t=2): 10 total reads and 168 total triangle leaves, graph vertex bill 346. Rolling-window encoding uses at most 21 leaves in a read, i.e. 43 vertices; dense parity rows could each cost 113 vertices. At E=0 each of the eight reads costs 15 vertices, and total 120 is simultaneously optimal in this compiler. This separates fixed read count, coefficient sparsity, graph size and peak graph width.

## Fresh archive routes
- [Steiner quadruple conductor-cancellation extremizer](https://github.com/eliottcassidy2000/math/commit/ae884bd3973a8b679e1d4121edd76c494089e9eb): the Cayley calibration is a literal quadruple-incidence schedule assigning every triple to one output.
- [June MDS/arc code versus relation support](https://github.com/eliottcassidy2000/math/commit/e76b2730a405b7759fcd6dff60e02daa41af353c): minimal column weight and full row rank are compatible, using polynomial windows rather than a dense code.
- [15–112–113 triangle square-sum leaves and Lee ball decomposition](https://github.com/eliottcassidy2000/math/commit/55773dd1ac6e2cec0010ddcd5623c4d593a9b168): distinguishes the private attachment inventory from the root carrier; each additional programmed leaf really costs two sites.

No claim these leaf totals are optimal for a three-hub factorized construction, nor that the local network makes an absolute shtuka.
