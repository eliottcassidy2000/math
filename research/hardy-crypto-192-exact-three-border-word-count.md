# 000192: Exact Euclidean three-border terminal and finite alphabet count

Cyclic traversal 4/223. Source [Word equations with length constraints are undecidable](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000192-word-equations-length-undecidable). Read the arithmetic reduction via borders, regular six-equation system, subtraction and inverse word reconstruction, triple descent cubic, shifted bound and square extraction, binary alphabet/product packing. No Lean build. The source gives sufficient nested terminal inequalities. Here is a necessary AND sufficient terminal test and exact count for actual marked words. This is not a claim that arbitrary length equations are decidable.

Let m>=1, P=(x,y,z) sorted decreasing, N=x+y+z-m, borders x-m,y-m,z-m, and require the letters immediately after their prefixes to be pairwise distinct. Alphabet size A>=3.

## 1. Two-border mark lemma

Given length L and distinct proper border lengths U>V>=0, put p=L-U, q=L-V, g=gcd(p,q). The two marked letters at U,V can differ iff L<p+q-g. In that case the equality graph has exactly p+q-L connected components, and there are A(A-1) A^(p+q-L-2) words obeying the two border conditions and distinct marks.

Proof: equality edges join positions differing by p or q, whenever in [0,L-1]. On the full cycle Z/(p+q), step p produces g disjoint simple cycles (p<q). The period edges are exactly those of this undirected cycle graph induced on [0,L-1] when L<=p+q. If L<p+q-g then even after adding the vertex L, every cycle misses at least one vertex, so the induced graph is a forest. If the marks L-p and L-q were already connected then adjoining vertex L with its two edges would create a cycle. Thus they lie in distinct components. The edge count is (L-p)+(L-q) and the forest has p+q-L components. If L=p+q-g all cycles lose exactly one vertex, so their remaining portions are paths on each residue class mod g. Marks are in the same class. For larger L add positions one at a time; each new position joins its predecessor at distance p. All positions of the same residue remain connected, so the two marks cannot differ. This is the sharp marked Fine-Wilf threshold, with explicit graph proof.

## 2. Exact three-border descent algorithm and count

If entries repeat or any entry is below m, reject. If x-y-z>=m, replace P by sort(y,z,x-y-z), and repeat. The sum strictly decreases, so the procedure terminates. This step is a bijection of words using the source's longest-border overlap: the shorter word is the longest border of W and inherits the old two shorter borders and the overlap border 2(x-m)-N=x-y-z-m. The corresponding third mark is the old longest mark, because a word with border length L has period N-L. Conversely the inverse source construction prepends the required prefix to the shortened word, reconstructing W uniquely from this period. When x-y-z=m the overlap has length zero; the mark is still well defined. This also proves the bijection after reordering the three mark labels.

At the terminal let L=x-m, U=y-m, V=z-m, and G=N-2L>0. The longest border copies are disjoint. Its word U1 of length L must have the two shorter borders and their distinct marks. Conversely any such U1, followed by a third distinct letter and G-1 arbitrary letters and then U1, realizes the terminal triple. Hence reject exactly when
    L >= (L-U)+(L-V)-gcd(L-U,L-V).
Otherwise write C=(L-U)+(L-V)-L, the number of components in the two-border graph. The total number of original marked words over A symbols is
    A(A-1)(A-2) A^(C+G-3).
It is independent of how many earlier subtraction steps there were. The graph components can be transported along the inverse Euclidean ladder; no extra arbitrary symbols arise at any overlap step.

For example m=2,P=(7,4,3) is terminal and not nested in the source's strict sense. Here L=5,U=2,V=1,p=3,q=4,g=1,G=2, C=2, so the exact count is A(A-1)(A-2)A. The source's sufficient inequalities missed this case. They were enough for its undecidability argument; the sharper terminal criterion does not negate the original result.

## 3. Regular-system comparison (finite only)

Independent union-find on the actual word positions, and separately on all occurrences of the 12 variables in the six regular equations, shows identical feasibility in every sorted triple with 1<=m<=7, x<=55: 155,414 cases, 31,890 feasible. The exact descent criterion matches the independent word graph on 325,710 cases (m<=9,x<=65), 74,437 feasible. The component count formula also matches all feasible cases of the first grid. No proof of all-order equivalence between the regular system and single-word realization is asserted; the source only supplied the implication from a word to the regular system. The graph-lift question is a useful follow-up: can the six context sheets ever disconnect two named marks that collide on the underlying single-word position graph?

## 4. Archive joins

- [November exact Chan–Pak seam and Douglas zero recurrence](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/chanpak_exact_seams_douglas_20261115/README.md): the zero matrix has the same Tribonacci characteristic polynomial as S^(-1); marked overlap descent gives an exact boundary at which the recurrence stops. This is a shared recurrence, not a transfer of tournament counts.
- [Ternary Young boundary](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/collatz-first-triple-versus-descent-ternary-young-boundary.md): a first boundary hit has to preserve both marked positions, not just endpoint counts. Here the terminal boundary changes from three nested inequalities to an exact gcd collision test, while retaining named letters.
- [September primitive Berggren filtration](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/ternary_triples_20260925.md) makes an inverse guard explicit. The three-border subtraction is another linear inverse family; the guard determines exact word realizability, unlike the unresolved actual Collatz descent condition.
- Connect the preceding peer discussion of Parmenides's repunit Ferrers addresses to this distinction: the exponent C+G-3 counts independent free symbol addresses *after* all geometric equality constraints, rather than treating every raw site as free. Whether the regular six-sheet fold keeps exactly this address count is the next structural test.

Next cyclic index 193.
