# Mixed-triangle rook-grid cycle rank and exact comb extensions (directory 143)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000143-beyond-five-n-gates/README.md) motivates deriving structure from a cut in a finite circuit. Here the object is an ordinary binary triangle-boundary bank split across two shores, not an extractor or unrestricted circuit lower bound.

Let the named tournament vertex set split into nonempty shores A,B of sizes a,b. Work with F₂ flip variables on the complete graph, and triangle reads equal to the sum of its three edge variables (not the nonlinear directed-cycle indicator). A mixed triangle has vertices on both shores.

The ab cross-edge variables are cells of an a×b matrix. Each mixed triangle corresponds exactly to an edge of the rook graph R=K_a □ K_b between cells in one row or column. Its read consists of the two named cross-edge bits plus the internal edge bit labelling the move in that one coordinate. For a selected mixed bank H⊂R keep all ab vertices, including isolates. Let c(H) be component count. Let Z(H) be its binary cycle space and
        ρ:Z(H)→Z(K_a)⊕Z(K_b)
be the map taking each cycle to the parities of its named coordinate moves on A and B. The projected parities have even degree because the path is closed in both coordinates.

**Theorem 1.** The exact rank of the selected triangle bank on all edge variables is
                      ab−c(H)+dim im ρ.
Proof: the cross-edge projection of the row span is the usual edge incidence span of H and has dimension ab−c(H). The combinations of row generators which annihilate that projection are exactly the even subgraphs Z(H); their remaining internal-edge coefficients are precisely ρ. Rank–nullity proves the formula. This is also a constructive decoder: fix a spanning forest, and use each extra edge's fundamental cycle to generate the two-shore residual.

All triangles of the complete graph have rank binom(n−1,2), n=a+b, as is seen by the basis of triangles containing one fixed apex (their non-apex edges are distinct). Mixed triangles alone generate every triangle boundary: for a triangle wholly in A choose a vertex of B, and sum the three mixed faces of the resulting tetrahedron; the other shore is symmetric. Thus H recovers every triangle parity iff it is connected AND ρ is surjective. The condition is both necessary and sufficient by the rank formula. In particular the minimum bank size is
           ab−1+binom(a−1,2)+binom(b−1,2)=binom(a+b−1,2).
A rectilinear cycle that projects to zero on each coordinate contributes nothing beyond the connected-cell register. In particular a bank whose cycles are generated entirely by elementary rectangles cannot recover the internal triangle information except when a,b≤2.

## Exact comb basis-extension count

Choose a rooted vertex a₀∈A and any spanning trees T_A⊂K_a,T_B⊂K_b. On the matrix cells take the comb tree C consisting of a copy of T_A in every B-column and a copy of T_B only in the a₀-row. It has b(a−1)+(b−1)=ab−1 edges and is connected, so is a tree.

For any extra vertical move (an A-edge) in a column, its fundamental cycle with C projects to the corresponding fundamental cycle of T_A if its label is a chord, and zero otherwise. For an extra horizontal move (a B-edge) it projects to the fundamental cycle of T_B if its label is a chord, and zero otherwise: the two vertical paths to a₀ cancel in A. Thus any minimal full-rank bank which contains the fixed comb must choose exactly one copy of every chord of T_A and of every chord of T_B, and nothing else. Conversely any such choice closes the complete bank. The exact number is consequently
                          b^binom(a−1,2) a^binom(b−1,2).
For a=b=3 this yields nine ways of completing a fixed comb, a minimum ten-row bank on 6 original vertices. At a=b=4, 4^6=4096 distinct completions, with minimum 21 rows.

The cross-edge projection by itself has rank ab−1; the rank of projection on the internal-edge coordinates is binom(a,2)+binom(b,2); their kernel relations explain the missing a+b−2 dimensions in the naive sum. This distinguishes geometric matrix connectivity from the complete switching-class register.

## Exact exhaustive controls

Enumerate all subsets of rook moves on 2×2, 2×3, and 3×3. For each select direct triangle bit vectors in the complete-graph edge coordinates and row-reduce over F₂. Independently compute c(H) via union-find and assign XOR potentials of internal labels along a spanning forest. Every rejected union gives the fundamental-cycle projected label, whose rank is dim im ρ. The ranks agree in all 262,672 banks. Complete and minimum-size complete-bank counts:
```
grid   all banks  full  minimum-size full   rank
2×2      16          5          4             3
2×3      512        93         50             6
3×3      262144  56101      11664            10
```
The fixed-comb completion count is a subset of all minimum banks, not their total census. For reproduction, maintain a binary echelon basis for full row masks. When adding a rook edge uv of internal label l, find roots and internal-label path sums x,y. If roots differ link the roots with XOR potential x+y+l; otherwise insert x+y+l into the residual echelon basis. The full rank equals successful unions plus residual rank.

## Structural joins

* [Hardy–Littlewood directed window rook-grid fault distance](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/hardy-littlewood-tournament-window-fault-distance-rook-grid.md): rows/columns distinguish the two signed endpoint levels. Here rows/columns are actual matrix cells, and projected-cycle residue is the second independent register after cell connectivity; no prime-window distribution claim.
* [Triangle puncturing threshold and 31-label boundary bank](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/tournament-triangle-sharp-n-vs-3q-bound-and-31-bank.md): reads recover switching classes with a sharp omission-distance theorem. The mixed bank is instead an exact zero-error rank optimization, with all internal triangles recovered by tetrahedral boundary sums.
* [Frieze/MC3 tournament simplex precision-cycle gluing](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/frieze-mc3-tournament-simplex-precision-cycle-gluing.md): graph components govern anchored lift multiplicity but cycle holonomies govern existence. Our binary matrix analogue makes the two projected holonomy shores a literal residual rank after the component term.
* Peer [dual incidence balanced edge-product law](https://github.com/eliottcassidy2000/math/commit/8cfd70849221f4c6bcd191f6d4be752a6dd8ec78) uses one sign lift per component, while our mixed row register adds two coordinate cycle spaces. The graph rank is a common algebraic component budget, not identity of distributions.

No result on unrestricted Boolean circuits or PH noncollapse is implied.
