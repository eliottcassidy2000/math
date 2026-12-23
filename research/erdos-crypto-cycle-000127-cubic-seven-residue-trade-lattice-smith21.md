# 000127 — seven is the first genuine cubic residue trade; Smith21 and two primitive relays

Cycle 194/223. Independent residue arithmetic. At five the four allowed centered zero-sum triple types have invertible integer histogram matrices (Smith15), so actual shared edge counts force exact equality. Seven is the first prime where that integer rigidity breaks. Here the complete hidden lattice has rank two.

For cubic common-margin labels q units modulo7, center by a=3q−S modulo7. Excluded residue is −S; scale if nonzero to excluded1. Sorted zero-sum unordered triple types, in the indicated fixed column order:
excluded0:
115,124,133,223,266,356,446,455.
excluded1:
000,025,034,223,266,356,446,455.
Each type's integer incidence column counts its labels among the six allowed residues, in increasing order. The two six-by-eight matrices are
A0=[[2,1,1,0,0,0,0,0],[0,1,0,2,1,0,0,0],[0,0,2,1,0,1,0,0],[0,1,0,0,0,0,2,1],[1,0,0,0,0,1,0,2],[0,0,0,0,2,1,1,0]],
A1=[[3,1,1,0,0,0,0,0],[0,1,0,2,1,0,0,0],[0,0,1,1,0,1,0,0],[0,0,1,0,0,0,2,1],[0,1,0,0,0,1,0,2],[0,0,0,0,2,1,1,0]].

Both have Smith diag(1,1,1,1,1,21). Every maximal minor divisible3 (column sums3) and7 (residue-weighted sums0 mod7), while the first six columns give determinant ±21. A unit five-minor is first five rows and first five columns in A0, first five rows and columns 1,…,5 zero-indexed in A1. Thus the Smith form follows without exhaustive minor census.

The complete integer kernels have bases:
A0: v=(1,−2,0,1,0,−1,1,0), w=(0,1,−1,0,−1,2,0,−1).
A1: v=(1,−2,−1,1,0,0,0,1), w=(0,1,−1,0,−1,1,1,−1).
Each pair is independent, killed by its matrix, and a two-coordinate minor is ±1 (take coordinates 0,2 for A0 and 0,4 for A1). Therefore they span the saturated integer kernel, not merely a rational subspace.

## Minimal true trade and its arithmetic readout
Each generator is a three-against-three change of triple types. Two-against-two changes are necessarily trivial over every abelian residue group: when the two old zero-sum triples are repartitioned, a new triple either keeps both/none of the old membership, or takes one item from the first and two from the second; zero sum then makes that one item equal to the omitted element of the second. Thus no changed multiset arises with only two triples.

For A0 the two B² changes modulo7 on v,w are 2,−2; for A1 they are 1,4, where B is centered triple product. These maps are surjective, so keeping no cofactor difference modulo7 imposes precisely an index-seven sublattice on the two-dimensional histogram kernel. Full residue histogram equality is stronger still. For example the A0 first nonzero trade is the literal K3,3 residue matrix [[1,1,5],[2,2,3],[4,4,6]]: all row/col sums are zero mod7, shores have different type multisets, B² sums differ by2. A1 similarly [[0,0,0],[2,2,3],[5,5,4]] gives difference1. Reverse the affine center/scale to recover unit factor residues. Such residue charts can be lifted to exact integer zero margins by correcting multiples of7 along a spanning tree (balanced total margins), then generic circulation separates labels. This is local feasibility, not an actual prime chart without further construction.

The five gate thus has no integer alias, whereas the seven gate has two independent true histogram relays plus a 21-torsion residue defect. The 103680 universal divisor stops below seven for a structural reason, not because a brute search happened to find an exception.

## Archive joins
* [Cyclic seven ramified Smith law](./littlewood-crypto117-cyclic-seven-ramified-smith-law.md): seven can enter a named integral torsion direction while a different rational register survives.
* [Prime palette multiway precision trade](./littlewood_prime_palette_multiway_precision_trade_20261213.md): the least nontrivial move requires three objects and changes the next readout.
* [Tree path Smith index ladder THM2774](../01-canon/theorems/THM-2774-tree-path-smith-index-ladder-and-binary-ternary-lattice-defects.md): distinguish primitive basis, torsion quotient and actual integer kernel.
* Weil's saturated F3³ carrier and Hardy's reciprocal-seven flags likewise require tracking the named field register rather than a single marginal. This is a new cubic-factor local theorem, not a Paley-density or Andrica proof.
