# One path and four cycles: a sharp ternary square-sum splice

This continues [the original reflection-orbit theorem](../../../01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md), the [microcosm atlas](../microcosm_squaresum32_metagraph_selector_20261116/MICROCOSM.md), the [Ferrers/cube comparison](../tournament_cube_zeckendorf_ferrers_packing_20261209.md), and the [Chan–Pak protected intervals](../chanpak_vitali_cross_order_band_20261209/README.md). The new contribution is a **sharp six-edge surgery**, including on 143 and 2024 labels and on an infinite congruence family of primitive Pythagorean triples. It is not a new general existence theorem for square-sum paths and does not prove Chan–Pak.

## 1. The two ternary places are literal

Let \((a,b,c)\) be a primitive Pythagorean triple, \(0<a<b\) for the constructions below, and put \(m=b^2,\ s=a^2\). On residues modulo \(m\), the two reflections \(x\mapsto-x\) and \(x\mapsto s-x\) compose to translation by \(s\). Since \(\gcd(m,s)=1\), their orbit graph is connected. The nonloop graph is a path: each reflection contributes at most one edge at a site and there are two missing incidences from fixed points of the involutions. Remove 0, which is an endpoint. The edges on \(1,\ldots,m-1\) sum to one of \(m,s,m+s\), all squares. This includes the 8-to-9 path at \(m=16,s=9\).

Multiply the triangle lengths by an odd integer \(q\), so now \(M=q^2m\) and \(S=q^2s\). Retain just the three **cold** square sums \(M,S,M+S\). The rotation by \(S\) preserves each residue modulo \(q^2\) and runs through its \(m\) labels. Reflections exchange \(r\) and \(-r\). The zero residue gives the original path scaled by \(q^2\); each of the other paired residues gives a cycle of size \(2m\). They are cycles rather than paths because a reflection can only have a fixed site in zero residue. Consequently the decomposition is one path and \((q^2-1)/2\) disjoint even cycles.

At \(q=3\) the nine residues can be displayed as the two balanced ternary digits \((-1,0,1)^2\). Negation is componentwise. Under this fold they give **one center, two axial pairs and two diagonal pairs**, i.e. \(1+2+2=5\). This is an exact two-dimensional address picture, not an identification of \(\mathbb Z/9\) with the additive group of a field: adding one can still carry to the other digit. It is also different from the [five-address Petersen budget](../pentagonal_moore_collatz_tournament_20261209/README.md). A single odd cycle saturates the degree-two Moore bound at its diameter; two Petersen rails account for five reachable cross-addresses within two edges; here five counts sign-orbits of a nine-sheet lift. The four new square-sum cycles themselves are even, hence not degree-two Moore graphs.

## 2. Why two-edge repair fails and six hot edges are optimal

An edge is **hot** if its square sum is not divisible by 3, so it is \(1\bmod3\). Every cold edge stays inside one sign-orbit sheet. A Hamiltonian path \(P\) preserves the two cold path endpoints if and only if its vertex degrees match the path-plus-cycles cover everywhere. In that case the value
\[
 \sum_{\{x,y\}\in E(P)}(x+y)=\sum_x x\deg_P(x)
\]
equals the baseline value. Hence the number of hot edges is divisible by 3. To stitch five sheets needs at least four cross-sheet edges (indeed at least five if both path endpoints project to the same sheet). Thus at least six hot edges are necessary for these endpoints, even allowing all the other square sums. Two-edge switches cannot supply them. For a single fixed hot sum \(z^2\), comparing with the three cold rails gives a stronger integer condition: each alternating exchange circuit with \(h\) hot edges changes its address by \(h z^2\) mod 9, so \(9\mid h\). Equivalently compare the old and new degree budgets mod 9. For the 143-label example even the nine-edge budget fails for \(z^2=169\): it would require \(A+B+C=9,\ 9A+16B+25C=169\) with nonnegative coefficients. This is \(7B+16C=88\), whose only nonnegative solution \(B=8,C=2\) already uses ten edges.

A **ternary splice** replaces the three alternate edges of a simple six-cycle by the other three. If the three removed edges come from three different components of a path-plus-cycles cover, and at most one is from the path, the three replacements join those components into one. This is seen by cutting the three edges and tracing the alternating circuit; a cut on the path leaves its original two endpoints, and a cut on a cycle makes one open segment. Two ternary splices on sheets \(\{1,3,4\}\) and \(\{0,1,2\}\) connect all five if their removed and added edges are distinct. (Sharing a vertex or sheet is fine.) After the first splice that shared sheet holds the merged component, and the second touches it and the remaining two distinct components.

### Two literal witnesses

For \((3,4,5)\), \(M=144,S=81\), the 143-label scaffold is closed with endpoints 72 and 81. The two exchanges, writing the alternating six-cycle in order with the first edge old, are:

- \(1,143,113,31,33,48\), closed back at 1;
- \(1,80,20,124,45,99\), closed back at 1.

Their square sums obey the exact ledger
\[
9^2+12^2+12^2 = 7^2+8^2+16^2 = 10^2+10^2+13^2 =369 .
\]
Each exchange alone leaves three components. Together they reach the proven lower bound of six hot edges and give one path.

For the earlier \((8,15,17)\) example, \(M=2025,S=576\). The 2,024-label scaffold is stitched with the same budget and original endpoints 288 and 576, using alternating circuits
\[
 (1,2024,92,484,477,99),\qquad (1,575,50,1975,426,1599).
\]
The equalities are \(45^2+24^2+24^2=46^2+31^2+10^2\) and \(24^2+45^2+45^2=25^2+49^2+40^2\). Again the old components have sizes \(224,450,450,450,450\), and the two splices use three sheets each, with their unique shared sheet equal to 1.

## 3. Infinitely many physical lifts

These two hexagon equalities in the first example are not coincidences. The old roots \((3a,3b,3b)\) can be reflected at the normals \((-1,-2,2)\) and \((2,-1,-1)\) respectively to give the roots
\[
 (7a/3,\ 3b-4a/3,\ 3b+4a/3),\qquad
 (4b-a,\ b+2a,\ b+2a).
\]
Both orthogonal reflections preserve the squared sum. The first is integral for \(3\mid a\). Assume \(a\equiv3\bmod27,\ b\equiv4\bmod9\). For the first circuit use old sums \((M,M,S)\) and the new squares in reverse order of the first displayed triple. For the second, use old sums \((S,M,M)\) and the new roots \((b+2a,4b-a,b+2a)\). Start both circuits at label 1; each edge with sum \(W\) sends its label \(x\) to \(W-x\). Equality of total old and new sums is exactly the closure condition. All residues mod 9 are those in the 143 example. The old component sets are thus still \(\{1,3,4\}\), \(\{0,1,2\}\) and the removed edges are distinct (the only shared component meets the two different sums \(M\) and \(S\) at 1). The new edge residue pairs are distinct.

For \(a/b\) near \(3/4\) and large \(b\), the computed labels lie in \(1,\ldots,M-1\): aside from the exact labels \(1\) and \(M-1\), their ratios to \(b^2\) tend at \(a/b=3/4\) to values strictly between 0 and 9. The six labels of the first circuit already have distinct residues. The second has two labels of residue 0, namely \(M-(b+2a)^2+1\) and \((b+2a)^2-1\); these are distinct near \(3/4\). Now choose Euclid parameters \(v=1+54j,\ u=2v+54\). They are coprime (\(\gcd(54,v)=1\)), of opposite parity, and \(u/v\to2\). Therefore \(a=u^2-v^2,\ b=2uv\) give infinitely many primitive triples with the required residues and ratio. Each has a minimal six-hot-edge stitch of the path and four cycles. This is a family of absolute sizes and boundary-preserving repairs, not every size.

## 4. Where Ferrers and \(q=1\) fit Chan–Pak

The square-sum stitch has a two-dimensional arithmetic shadow: with fixed numbers of removed edges and only three possible old square sums, two multiplicities are free and the third is their remaining budget. The legal multiplicities are lattice positions in a triangle. The equal-sum equation cuts a line through it; label ranges, residues and component incidences decide which points are physical. The 169 example shows a line that misses the triangle, whereas the two three-square reflectors hit it and also preserve the physical incidence.

On the tournament side there is already a literal [Zeckendorf ribbon](../zeckendorf_aliquot_permutohedron7_20261130/README.md): on \(m\) seams the uncoloured packs are \(F_{2m+1}\), addressed by the no-adjacent-ones words on \(2m-1\) slots, but restoring one binary colour per cycle gives \(3^m\) Hamilton paths. Counting only the marked elementary triangles can falsely give 21. Thus an exact ternary encoding can coexist with an extremely sparse exact count spectrum.

The Ferrers staircase removal is an exact shared counting lens: from \(1\le i_1<\cdots<i_k\le n\) with \(i_{j+1}-i_j\ge2\), subtract \(j-1\) from \(i_j\) to get a plain \(k\)-subset of \(n-k+1\) slots. The area polynomial of the resulting Ferrers rectangle is the Gaussian binomial; evaluating the formal parameter at 1 counts the ordinary subsets. This is what the field-with-one-element analogy can safely retain: the weights disappear but the combinatorial addresses remain. It does not supply an actual field or turn the tournament's weight 2 into a selectable digit.

The [square-sum cutoff reported by Gerbicz](https://oeis.org/A090461) is 25 for paths (cycles from 32), preceded by the irregular finite prefix. The tournament microcosm's \(3\,|\,1\,|\,6\,|\,1\,|\,21\) around 7 and 21 and the protected Vitali windows are real structure, but the corresponding all-order cutoff is not proved. The transferable principle from the splice is specific: **allow two three-way repairs to share a boundary piece, while each balances its signed budget exactly**. Neither arbitrary branching nor keeping the one-sided counts is sufficient. The [two-ended tournament repair](../chanpak_cube_two_ended_seam_20261209/README.md) has a physical determinant-one cancellation; the next task is to place two such compatible repairs at the target height, retaining the shared middle state. No identification of the square-sum budget with the tournament path-count budget is asserted.

Run [the replay](replay.js) for full paths on 143 and 2024 labels, checks of the endpoints and the six hot edges, and parameterized splice checks.
