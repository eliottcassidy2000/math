# The two 64s: an 8×8 atlas, a sharp rank law, and an obstruction

The [mod-9 Sudoku shadow](sudoku-mod9-polynomial-shadow-and-exact-separator.md) leaves four states per residue class r: D={r,r+3,r+6}, or a triple T_j={r+3j,r+3j,r+3j} for j=0,1,2. These are multisets, not ordered column fillings. The [order-five tiling atlas](../05-knowledge/results/littlewood_seam_64_tilings_catalan_cubic_paley_4_27_20261212.md) fixes the spine 0→1→2→3→4 and has six independently flippable chords. This is a comparison of finite state spaces, not a speedup of the [subexponential Sudoku solver](https://github.com/archie-mckenzie/subexponential-sudoku).

## Explicit atlas

Pair the chords (02,24), (03,14), (04,13). Encode D as 00 and T_0,T_1,T_2 as 01,10,11, respectively. This identifies the column fiber with the entire marked tiling cube. The auxiliary tournament reflection (reverse the spine and take converse) swaps the two bits in the first two pairs and fixes the third, a legitimate Sudoku relabeling swapping T_0,T_1 independently in the first two residues. This is a favorable normalized dictionary, not a claim of preserving all possible moves.

Take the first bit of each pair as the row x in {0,1}³, the second as the column y. This is an 8×8 atlas of 64 cells (not a claim there are only 64 binary 8×8 matrices). Its eight defect masks B_S are binary matrices with entry 1 exactly when x OR y has support S. The clean and defective local factors are
  D0 = [[1,0],[0,0]],   D1 = [[0,1],[1,1]].
Thus B_S is the Kronecker product of D1 on S and D0 off S. Over **every** field,
  rank(B_S)=2^|S|,     number of ones=3^|S|.
In particular the four rank/support pairs are (1,1),(2,3),(4,9),(8,27). This is a matrix invariant of the *defect*, not the rank of an arbitrary matrix made from 64 labeled tournament bits. The eight masks partition the matrix. Smooth-looking mod-9 tests cannot see any of this; the [mod-27 quadratic reads](sudoku-polynomial-shadow-minimum-band-corruption.md) recover the defect support, not the choice of repeated symbol.

Within this marked atlas the support is the coarsest complete report for arbitrary independent 'is the class clean?' queries. It does **not** respect the metagraph complement that flips all six chords: complement pairs the clean column with the all-triple column. So not even validity descends to the [order-five complement-line report](../05-knowledge/results/radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md). This also rules out replacing the solver's integer marker by that particular 20-state tournament quotient.

## Physical moves obstruct any unmarked isomorphism

An edit of a column multiset costs one per changed occurrence. In a fixed residue class D→T_j costs 2 and T_i→T_j costs 3 for i≠j. The graph of minimum-cost nontrivial changes on the 64 states is therefore the Cartesian product of three 3-leaf stars. The all-clean state has degree 9; the all-triple states have degree 3. The tournament single-chord graph is Q6, degree 6 everywhere. No choice of encoding makes these graphs isomorphic.

Even forgetting edit costs, the three independent cyclic relabelings of the three symbols in each of the three residue classes act faithfully as C3³ on the 64 columns. A cube isomorphism carrying all those relabelings to Hamming isometries would embed C3³ into Aut(Q6)=C2⁶⋊S6, whose order contains only 3². Thus no alternative bijection fixes full relabeling equivariance, either.

## Board join: XOR detects something real, but not everything

For one residue in one Sudoku stack, three 3×3 boxes contribute three copies of each symbol in total. If every column passes the mod-9 shadow, the three local states must be (D,D,D) or a permutation of (T_0,T_1,T_2): if m columns are distinct the total multiplicity of symbol j is m+3t_j=3. This is a necessary and sufficient test for that **stack inventory**, not a claim that arbitrary stacks glue to valid rows and boxes.

In F2² language, write the first two states x,y. They determine the third z=x+y, but the XOR identity alone accepts 16 triples and the true inventory accepts exactly 7. The nine extra triples are permutations of (0,x,x) for nonzero x. The missing check is exactly 'rank 0 or rank 2' for the two-column pair (x,y): a rank-one pair is the ghost. Thus XOR becomes exact when paired with a rank-one rejection, whereas taking XOR as a complete gluing rule fails even before ordinary Sudoku constraints are restored. This is separate from the earlier [five additive mod-27 reports](sudoku-mod27-five-additive-trits.md), which decide validity after legal rows and boxes have already enforced stack inventories.
