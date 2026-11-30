# Reframing the tournament tiling board: odd path signatures, cycles, and modular tiles

2026-11-30. Extends [the exact presentation dictionary](../../../01-canon/theorems/THM-1430-the-tiling-class-metagraph-dictionary-and-which-tricks-pay.md), [seven-site path gauges](../seven_vertex_tiling_gaps_paley_flags_20261130/), [the modular table reconstruction](../blue_gate_collatz_octant_20261130/TABLE.md), and [the marked 105/210 quotients](../matching_105_210_octavian_shell_switch_20261130/). The focus is which observations survive after changing the \(n-1\) fixed edges, not just re-drawing a cube.

## 1. One uniform fibre rule, different observers

Fix labelled vertices and any oriented frame F with \(n-1\) prescribed pairs. The other \(\binom{n-1}2\) pairs give one bit each. Let \(E_F(T)\) count spanning bijections from the labelled frame to T that preserve those arcs (not the unset pairs). The number of tiles in the isomorphism fibre of T in this chart is exactly
\[
        t_F(T)=\frac{E_F(T)}{|\operatorname{Aut}(T)|}.
\]
An isomorphism from a completion to T gives an embedding, and exactly the postcomposition orbit of an embedding gives that same completion. These orbits are free: fixing a full ordered labelling fixes every vertex. This distinguishes prescribed labelled roles from additionally identifying the automorphisms of F.

For a directed path frame, \(E_F=H\), and \(t=H/|\operatorname{Aut}|\). Tournament automorphism groups have odd order (an involution would reverse at least one unordered pair), so both H and t are odd, but need not be equal. Some exact examples:

| Same reading | Hidden difference |
|---|---|
| t=1 at order 5 | The transitive class has H=1; a directed triangle with two singleton components has H=3 and automorphism order 3. |
| H=15 at order 5 | Two classes have automorphism orders 3 and 5, hence fibres 5 and 3. Rows \((16,9,3,5,14)\) and \((24,17,3,6,12)\), bit j of row i marking \(i\to j\). |
| t=9 at order 7 | The Paley board has H=189 and automorphism order 21; a rigid H=9 core with two singleton paddings also has t=9. |

Thus raw fibre collisions are not automatically small-integer path-count coincidences. The following comparisons use **the same isomorphism class** across several frames; re-gauging a labelled tournament by switching on a tree does not preserve that class in general.

## 2. Change the arrows of the path before changing its shape

Let D be the set of backward positions in the reference path word and put \(E_D=E_{F_D}\). If \(S\) is a set of path breaks, summing over \(D\subseteq S\) releases precisely the constraints at the breaks:
\[
 \sum_{D\subseteq S}E_D(T)
   = \sum_{(A_1,\ldots,A_k)}\prod_{i=1}^k H(T[A_i]).
\]
The right side is over ordered blocks having the successive lengths cut out by S. Indeed each segment is a freely chosen directed Hamiltonian path and the released interfaces impose no condition. Möbius inversion recovers all exact signed-path observers from these block readings. For a single break at \(j\) the alternate path has
\(E_{\{j\}}=\sum_{|A|=j}H(T[A])H(T[V\setminus A])-H(T)\).
At \(j=1\), this is a single-deletion sum minus the original height.

**Parity recipe.** Rédei on each block shows that the released-cut sum modulo two is the multinomial of the segment sizes, independent of T. Inversion proves the orientation-parity theorem in this labelled frame convention, cf. [Forcade’s path parity, §7.6](https://www.math.ucdavis.edu/~saito/data/digraphs/bang-jensen-gutin_digraph-book.pdf) and [El Sahili–Abi Aad](https://doi.org/10.1016/j.disc.2019.111695). Equivalently the multinomial contributes 1 precisely if the segment sizes add carry-free in binary. Every pattern is odd when \(n\) is a power of two: no nontrivial split adds carry-free, and the no-break term supplies 1 in every inverse sum. For one reversed arrow at position \(j\), oddness is equivalent to \(\binom nj\) even. For instance \(n=5,j=2\) is an everywhere-odd observer different from the directed path, with the same tile count before taking the fibre. Since the automorphism order is odd, each of these parities also holds for \(t_D\).

With the full labelled signature deck, \(\sum_D t_D=n!/|\operatorname{Aut}(T)|\), since each vertex order has exactly one signature. Thus the total over charts recovers the automorphism order, which the single directed-path chart loses. In particular it gives \(H=n!\,t_\varnothing/\sum_D t_D\).

**But this entire deck has one exact ceiling.** It is equivalent, before the common automorphism divisor, to inventorying vertex-disjoint **directed odd-cycle packs by their multiset of lengths**. To see this, let \(p_\ell=\sum x_i^\ell\). The ordered-block counts above are the monomial coefficients of
\[
       \sum_{\mathcal P}2^{|\mathcal P|}
           p_1^{\,n-|V(\mathcal P)|}\prod_{C\in\mathcal P}p_{|C|},
\]
by the [Grinberg–Stanley odd-cycle packing formula](https://arxiv.org/abs/2307.05569) in each block. A packed cycle occupies one block, and each uncovered vertex may be placed independently. With at least \(n\) variables the power-sum monomials are a basis over \(\mathbb Q\), so both directions of the equivalence hold. This is the Rédei–Berge symmetric function written in the frame vocabulary (up to sign convention for the descent set), not a new identity for it. It explains why rearranging the order of strong components leaves **all** path-signature readings unchanged: directed cycles are confined to each component, and all their packs just multiply. Consequently the alternative path family is a strong observable, but not a complete isomorphism test even up to converse.

## 3. Hold nonpath edges instead: exact collisions and their repairs

* **Balanced star at odd order \(n=2k+1\).** Prescribe \(k\) incoming and \(k\) outgoing spokes at the centre. The fibre equals \((k!)^2\#\{v:d^+(v)=k\}/|\operatorname{Aut}(T)|\). The word \(C_3\triangleright1\triangleright1\) and the word \(1\triangleright C_3\triangleright1\) have the same H=3, t=1, and all signed-path readings agree. Yet their star fibres are 0 and 4, respectively. Their SCC orders distinguish them even without a root and up to converse. This frame deliberately sacrifices universal coverage and exposes a degree-based placement invisible to the path observer.
* **Directed cycle and path.** Prescribe a directed \(k\)-cycle and a separate directed path of order \(n-k\ge1\). The number of prescribed arcs is again \(n-1\); the exact numerator is \(k\sum_C H(T-V(C))\), over unrooted directed k-cycles. For even k it is automatically even. Thus a legal \(n-1\)-edge chart is not automatically a spanning-tree switching gauge or an odd observer. This frame reads even cycles that the entire path deck can miss.

In particular, the strong rigid five-site pair with row vectors
\[
(16,1,3,7,14),\quad (20,1,2,7,14)
\]
has \(H=t=9\), the complete signed-path deck agrees, and both balanced stars give 4. The cycle-4-plus-isolate frame gives **12 versus 8** (three versus two unrooted cycles). This is the first possible order for a non-converse collision of whole path decks: on four vertices H alone separates all classes except the two converse orientations of a triangle with a singleton. The difference in four-cycle counts proves the displayed pair is not isomorphic even up to converse. A strong rigid six-site pair at H=29 gives a second example, with cycle-4-plus-edge fibres 24 versus 28. Neither observer is a complete replacement for all others.

## 4. A modular tile address rather than an arbitrary triangular permutation

Use vertices \(\mathbb Z/n\) with n odd. A pair has unique coordinates
\[
 m=(x+y)/2,\quad d=\pm(x-y)/2,\qquad
 \{x,y\}=\{m-d,m+d\}.
\]
Choose one representative \(d\in\{1,\ldots,(n-1)/2\}\) of each ± class; use a fixed arrow convention \(m-d\to m+d\) for the bit. The m rows are near-perfect matchings (each misses just its midpoint). The d columns are cycles of translation by \(2d\), possibly disconnected when d is a nonunit. Translation moves m; scaling by a unit sends \((m,\{\pm d\})\) to \((um,\{\pm ud\})\), reversing a bit if the chosen sign representative flips. Negation is reflection of rows and exchanges the endpoints of each pair at row m=0. These are actual labelled actions, not claims that a lone rearrangement of tiles changes a fibre.

* For a unit d, cut one arc from its directed column and fix the remaining \(n-1\) arcs: the frame is a Hamiltonian path. The free board has \((n-3)/2\) complete columns and one closing tile. For a nonunit d with \(g=\gcd(d,n)\), cut one edge in each of its g cycles and choose g−1 intercomponent edges that connect the quotient as a tree. This gives new spanning-tree frames of the same size, often branched, and a table marked by which sockets join the components. The exact difference between the two boards is the failure of modular multiplication by d to be a bijection, not a change in the count of free slots.
* If n is prime, one can use the triangular cells of the **multiplication table** itself. The product at a pair is \(xy=m^2-d^2\); the pair is recovered from \((m,xy)\) as the two roots of \(z^2-2mz+xy\), so the midpoint-resolved product is an injective address. For composite n this can fail: at mod 15 the distinct pairs \(\{\pm1\},\{\pm4\}\) give the same midpoint and product. Retaining ±d restores the whole board at every odd modulus. Keeping only the product generally loses information even in a field.
* At prime p the cells of zero product are exactly the star at 0, so freezing them is a literal alternate \(p-1\)-edge gauge. For \(p\equiv3\bmod4\), give \(0\to x\) to squares and \(x\to0\) to nonsquares. The balanced-star chart is then preserved by the multipliers that are squares; nonsquares map it to the converse frame. On the free nonzero pairs, full unit scaling gives one short antipodal orbit of size \((p-1)/2\) and \((p-3)/2\) full orbits of size \(p-1\), indexed by \(y/x\) up to inversion. At p=11 this is one pentagonal and four decagonal strips, totaling 45 free slots. This upgrades the old one-eighth-table heuristic: swap or sign symmetries of the arithmetic product cannot be used to discard arrows without recording their effects on the tile orientation.

## 5. What happens to blue geometry when the fixed edges move

Suppose a label reflection \(\rho\) is an involution fixing at most one vertex and taking F to its converse. Relabel by \(\rho\) and reverse all arrows, an involution on the F-chart. A free pair fixed as a set is necessarily an exchanged pair of endpoints, so its own bit is unrestricted under the involution. Every transposed pair of free pairs uses one independent bit (possibly with a complemented mate). If the m free slots contain f fixed pairs, there are \(2^{(m+f)/2}\) symmetric boards.

For an invariant spanning **tree** the number of exchanged-endpoint edges in the frame is forced: zero if \(\rho\) fixes one vertex, one if it fixes none. In the first case distances from the fixed vertex forbid an exchanged edge; adjacent vertices in a rooted tree have different depths. In the second case the central edge of the path from any vertex to its image is exchanged. Two such edges would have individually fixed midpoints and force the path between the midpoints to be fixed, including a vertex, a contradiction. This proves that *all* reflection-compatible tree charts have the same symmetric-board exponent \(\lfloor(n-1)^2/4\rfloor\), even while their fibres change. Complementing all the free bits commutes with the reflection; for a nonempty cube the symmetric boards give half as many blue pairs.

A non-tree frame can move that exponent. On \(\mathbb Z/5\) with reflection \(x\mapsto -x\), take \(0\to1\to4\to0\) and \(2\to3\). Both antipodal pairs have been frozen. There are now only **8** symmetric boards (no fixed free slots), versus **16** in any compatible tree chart, though both cubes have 64 boards. It is the number of fixed pairs left free, not the triangular drawing, that controls the change. This gives a controlled way to vary blue counts without identifying the resulting chart's graph with the old metagraph.

Run `node replay.js` for the exact small-order checks, modular address controls and the two collision witnesses. No new claim about the exhaustiveness of the Chan–Pak spectrum is made.
