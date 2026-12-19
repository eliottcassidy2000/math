# Project Zeros: exact cancellation budget for saturated joins along a tree

## Source edge

In original [P.M50779 lines 214–219](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L214-L219), w241798 expresses local join defect w640768 as the local defect of the genuine addition matrix [I I] on the two-block subspace w550236; w868590 passes from the extended local defect to its real value. In the [pinned reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L220-L225), these are localJoinDefect, localDefect and blockSum2 at the same edge. The composition lemma w084943 there retains a kernel term rather than adding the two defect scalars blindly. Below is an exact ordinary-lattice consequence of this distinction, proved directly. No new Lean compilation, extension of the abstract system, or geometric gluing is claimed.

## Local overlap erases exactly the diagonal lift

Let L be a finite free integer lattice. For a marked set of leaves U carrying primitive sublattices, let R_U be their literal sum and J_U its saturation in L. At a binary-tree root joining two disjoint sets of leaf labels U,V, keep both J_U and J_V, and write
```
c(U,V) = [ J_(U∪V) : J_U+J_V ],
o(U,V) = [ J_U∩J_V : R_U∩R_V ].
```
The first index is the immediate saturated join cost; the second is finite since the two intersections have the same rational span. There is an exact sequence
```
0 → (J_U∩J_V)/(R_U∩R_V)
  → (J_U/R_U)⊕(J_V/R_V)
  → (J_U+J_V)/(R_U+R_V) → 0.
```
The first map uses x↦(x,−x); the last uses addition. If x+y=a+b with a∈R_U and b∈R_V, then x−a and b−y agree and lie in J_U∩J_V. This verifies exactness without any freeness or splitting of the finite quotients.

Across the tree the absolute index identity is
```
[J_all : R_all] = ∏_(internal nodes) c(U,V) / o(U,V).
```
It follows by taking the index in the exact sequence, multiplying by c(U,V), and telescoping; each primitive leaf starts with index one. At a fixed prime the same identity becomes an additive valuation balance. Thus the naive sum of immediate costs is the true defect plus the sum of overlaps erased by internal saturations. Those corrections are not an artifact of the choice of coordinates. If the rational spans of the leaf sublattices form a direct sum, the overlap terms all vanish.

## Prime-wise zero cost does not buy a global zero-cost tree

For every N≥2, take the three primitive columns (1,0), (1,N), (1,2N+1) in Z². Their pairwise determinants have respective magnitudes N,2N+1,N+1 and gcd one. All three generate Z² by Smith normal form. Every bracketing, however, first joins a pair and pays its determinant, at least N. The root then pays nothing and cancels the entire first cost through its overlap term. In particular the minimum *total immediate log cost* of a single integral bracketing is log N, although at each prime separately some bracketing has zero immediate cost at that prime. The latter follows because a prime cannot divide all three minors (indeed the three are pairwise coprime). One can check the obstruction without search: the shortest first join is the pair of determinant N, and no other internal cost can be negative.

The earlier [paired image/kernel source test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c60fcfc7166e33e0cd902117d62c615ee9df1309/sources/heraclitus-project-zeros-image-kernel-defects-paired-across-precision.md) shows that independent local losses need to be named; the [signed-cycle fiber product](https://github.com/eliottcassidy2000/math/blob/dc0b45e1100d09143e34ff7d0ba304f35601d1a0/research/heraclitus-signed-cycle-double-cover-marked-fiber-product.md) gives another instance in which a compatibility statement is stronger when the actual common register is retained. Here the register is the integral intersection quotient with its signed embedding into two child defects. This is also why formal reassociation of addition alone, though exact, does not preserve the sum of intermediate saturation costs.
