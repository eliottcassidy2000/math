# The sharp three-reader one-erasure budget on EVERY finite group multiplication table

Dec 22, 2026. Independent nonfield extension of Parmenides's universal affine-plane remainder theorem ([proof](https://github.com/eliottcassidy2000/abstract-structures/blob/73f985d04e0e9abc93690fc7526221a525162a88/abstract-concepts/affine-all-prime-power-directions-one-erasure-sharp-remainder-theorem.md)), Hardy's online cover law and Cauchy's coset obstruction. Here the square matrix is an arbitrary finite group multiplication table, including nonabelian groups, not a finite field or an affine plane.

Let G be of order q, with q² cells (x,y) and three named reader classes row x, column y, symbol xy. Seek one-fold coverage with one announced erasure of a physical reader, which cannot be reread. Then the exact worst-case successful-read cost is **2q−1**, and the worst-case number of attempts is **2q** (at q>=2). Offline cost is q. The proof does not assume commutativity, coordinates in a field, or a cyclic table.

## Stronger private-point theorem

For any inclusion-minimal clean cover with N selected readers, EVERY selected reader has at least 2q−N private cells, i.e. cells hit by that reader alone. This is informative for N<2q.

Let A,B,C be omitted row, column and symbol sets. A cell is uncovered iff x in A,y in B,xy in C. Thus AB disjoint C. Minimality means the selected symbol set is exactly AB: any selected symbol must have a private cell, necessarily a representation xy of that symbol with x in A,y in B; and every such symbol must be selected. For each t in AB, the Kemperman representation inequality gives
    r_(A,B)(t) >= |A|+|B|-|AB| = |A|+|B|+|C|-q = 2q-N.
A proof from the classical unique-product theorem suffices: keep one representation t=xy and delete from A the distinct first factors of all its other representations. The smaller product set is contained in AB and its marked t has a unique representation. The Kemperman unique-product bound |A'B|>=|A'|+|B|-1 gives the claimed inequality. Primary source: [Kemperman, On complexes in a semigroup, 1956](https://doi.org/10.1016/S1385-7258(56)50032-7); the unique-product theorem is explicitly restated in Theorem 2.2 of [On linear versions of some addition theorems](https://arxiv.org/pdf/0802.3523).

For rows use the product set C B^(-1), since row x is private at y iff xy in C and y in B. For columns use A^(-1) C. The same theorem applies, with the same deficit 2q−N. If a product involves an empty factor then it contains no selected essential reader in that direction, so no exceptional case is needed.

For abelian G there is another proof: with H the stabilizer of the product/sumset, Kneser bounds the total missing elements in the occupied H-cosets by |H|−(2q−N). Any one represented element has >=|H| minus that missing budget representations within its representing cosets. This also explains why partial coset inflation cannot escape the private-cell charge.

## Chronological adversary

Consider the deterministic all-success path of any proposed strategy (randomized zero error in worst-case is no stronger). Pick an inclusion-minimal subcover of its final reader set, with N lines. Erase the last requested reader of this subcover. All N−1 others were already successful. There are at least 2q−N private cells of the erased reader; any distinct reader intersects it in at most one cell, since a group table is Latin. Even prior extra successes cost at least one per repaired cell. Total successes are therefore at least N−1+(2q−N)=2q−1. If N>=2q the N−1 bound is enough. Upper bound: read all rows; on an erasure, switch to all columns, wasting at most q−1 prior successes.

## What fails for an arbitrary Latin square?

The group assumption is doing work. The following order-six Latin square has a 3×3 northwest block with four symbols, one occurring only once:
    0 1 2 3 4 5
    1 2 0 4 5 3
    2 0 3 5 1 4
    3 4 5 1 0 2
    4 5 1 2 3 0
    5 3 4 0 2 1
Omit rows and columns 0,1,2 and symbols 4,5. This is an inclusion-minimal N=10 cover: each selected row or column has a private cell (among its unselected cross-class lines), and each selected symbol 0,1,2,3 occurs in the northwest block. But selected symbol 3 has just ONE private cell, less than 2q-N=2. Hence the private-point inequality does not extend to general Latin squares. A complete finite prefix DP nevertheless gives exact live success cost 11 on this particular square, so the counterexample is to the lemma, not to the live optimum conjecture for arbitrary Latin squares. DP: for each selected subset S precompute the union of complements of all covers T containing S and satisfying |T|<=B. A next read i can be made iff that union contains i (a completion exists if i is erased) and the successor S∪{i} wins on the no-erasure branch. At B=9,10 the empty prefix loses; at B=11 reading rows suffices.

## Literal arithmetic checks

Enumerate A from the exact complement of C B^(-1), exhaust all B,C, discard covers with a selected reader without a private cell, and count every retained reader's private cells directly by its product table. Tested positive-deficit minimal covers for cyclic orders 2..10, C2×C2, C2³, C3², and nonabelian dihedral groups of orders 6 and 8. Totals 92,422 minimal covers and 1,579,290 named reader checks. Dihedral cases separately: 736/7,992 and 5,311/79,176 (covers/reads). No failures. The proof, not the census, supplies all finite group orders.

## Three fresh archive routes

- [July S24 left/right half-tiling square complex](https://github.com/eliottcassidy2000/math/commit/6dc6240447053be1d0c73c1e1ddecade202eac37) distinguishes the abelian flip cube from a genuine nonabelian carrier. Here row and column are left/right input factors in the actual group multiplication table; associativity via the product theorem is decisive.
- [S684 alternating-group Cayley distance spectrum](https://github.com/eliottcassidy2000/math/commit/24566e52082aa5b051516b44673bcb76b2fb01f7) illustrates a spectral bound that misses combinatorial growth; the present bound prices a named private incidence rather than an aggregate spectrum, even on nonabelian carriers.
- [S116n32 five tournament clocks](https://github.com/eliottcassidy2000/math/commit/6ae8ea836d6353b56c7d948d74bb41c03f992f71) distinguishes a physical hitting sequence from a scalar clock; here the final successful-reader clock cannot be inferred from the offline cover size.

This does not prove an unmarked A000568 theorem, a field-free version of the arbitrary-number-of-directions affine result, or the general Latin-square live problem. It supplies a sharp multiplication-table dictionary beyond field geometry.
