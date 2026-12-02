# The 27, 31, 33 square and a ternary decoder for 189 paths

**PROVED with finite-exact witnesses.** Two disjoint arc reversals on one strong tournament give the four Hamiltonian path counts $27,31,33,37$. Two disjoint reversals on another strong tournament multiply every corner by seven. There is also a geometric realization of $7\cdot27$ in the Paley tournament: identifying paths under translation gives exactly the paths of the ordered join of three directed triangles, via an explicit three-trit decoder. These mechanisms have different symmetries.

## Two physical arcs and their septuples

Let $H(T)$ count directed Hamiltonian paths. In the following row masks, bit $j$ of row $i$ means $i\to j$. The bits $a,b$ specify independently whether to reverse the indicated pair.

| Board | Outgoing masks, starting at vertex 0 | Pair $a$ | Pair $b$ | $H_{00},H_{10},H_{01},H_{11}$ |
|---|---|---|---|---|
| Seven vertices | 2, 4, 33, 7, 15, 91, 31 | 2,4 | 0,3 | 27, 31, 33, 37 |
| Eight vertices | 2, 12, 41, 81, 39, 75, 151, 63 | 0,2 | 1,5 | 189, 217, 231, 259 |

All eight tournaments are strong and rigid. Thus in particular the same marked construction realizes the two primes 31, 37 and both septuples. The mixed change vanishes on both boards. Literal path enumeration also distinguishes equality of counts from a sevenfold map preserving membership in all corners: 14 vertex orders are paths in all four lower corners, while 137 are paths in all four upper corners. Such a map would require $7\cdot14=98$. The arithmetic pair $31,33$ also occurs as $|\mathbb F_{32}^{\times}|,|\mathbb P^1(\mathbb F_{32})|$. That projective completion adds two points. Here only 14 of the 31 paths are among the 33 paths on the same labels. [Prime/septuple reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md) · [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)

**What recurses.** Ordered join with a common tournament multiplies both squares by its height and preserves the sevenfold relation. For a strong construction instead, replace vertex 6 of the smaller board or vertex 7 of the larger board by a nonempty module $R$, with its exterior arcs inherited uniformly. Write $h=H(R)$ and $f$ for the number of ordered partitions of its vertices into two nonempty directed paths. The two independently usable transfer laws are
$$
\begin{aligned}
 H_{\rm small}(a,b;R)&=(27+4a+6b)h+(12-a+2b)f,\\
 H_{\rm large}(a,b;R)&=7(27+4a+6b)h+(86+11a+22b)f.
\end{aligned}
$$
The marked site has a unique inneighbor in every corner. Every new visit to the module after a departure consumes that inneighbor, allowing at most two visits. A one-visit quotient word contributes $h$, and a two-visit word contributes $f$. The two-visit coefficients in corner order are $12,11,14,13$ and $86,97,108,119$. To verify each coefficient, replace the module by a two-vertex transitive tournament: its two one-vertex paths have two ordered placements and its spanning path is unique. Substitution preserves strongness because the quotient is strong and a directed cycle through the module lets one travel between any two of its vertices through the exterior. [General walk-content substitution, THM-3121](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md)

For a common $R$ the sevenfold discrepancy is exactly $(2+18a+8b)f$. More strongly, even **two independently chosen modules** cannot produce proportional four-corner counts at these marks, except for the original singleton choices. The baseline and the two gains have vectors in the spans of $T,L$ and $T,U$, respectively, where
$$
 T=(27,4,6),\qquad L=(12,-1,2),\qquad U=(86,11,22),\qquad \det[T,L,U]=-248.
$$
Their spans meet precisely on the $T$-line. Both two-visit coefficients must therefore vanish, and every tournament with at least two vertices supplies a two-path cover by cutting one spanning path. With singleton modules the ratio is seven. A separate finite test permits arbitrary outgoing contacts for one new vertex on each board, fixed across its four corners. None of the $126\cdot254$ pairs of mixed contact sets preserves sevenfold scaling. This last test concerns these two labelled boards and the indicated matching of corners.

## The Fano planes visible along a Paley path

Orient $x\to y$ in $\mathbb F_7$ when $y-x\in\{1,2,4\}$. A path starting at a chosen vertex is specified by its six steps $2^{w_0},\ldots,2^{w_5}$ with $w_i\in\mathbb F_3$. It is spanning exactly when its seven partial sums, including zero, are distinct. Translation removes the starting vertex. Multiplication by two adds one to every $w_i$.

There is an incidence interpretation of each turn. The seven translates of $\{0,1,3\}$ are the lines of a Fano plane, since its six nonzero directed differences occur once each. Negating these lines gives a second Fano plane. Three consecutive path vertices lie on a line of the first plane exactly when the step exponents increase by one; a decrease by one gives a line of the second plane. Equal exponents give a transitive triple. To see this, translate the start to zero and divide by the first step. Multiplication by two preserves both line systems, and the three possibilities are $\{0,1,3\}$, $\{0,1,5\}$ and $\{0,1,2\}$. [Related Paley–Fano incidence construction](../prime_clocks_plane_tournaments_20261201/FANO.md)

**Exact decoder.** Read $w_1$ and $w_3$. Read $w_5$ if they agree, or $w_0$ if they differ. These three trits parameterize all translation classes bijectively. Subtract $w_1$ from every entry. The resulting words, indexed by the second and third normalized trits, are

| $w_3-w_1$ | 0 in the last read | 1 in the last read | 2 in the last read |
|---:|---|---|---|
| 0 | 000000 | 100001 | 001002 |
| 1 | 001121 | 100112 | 200100 |
| 2 | 002200 | 100220 | 202211 |

Completeness follows by the partial-sum test on the $3^5$ words with $w_1=0$. Adding $w_1$ back restores the original word. Thus there are $27$ translation classes, giving $189=7\cdot27$ paths after restoring the start. A directed triangle has three spanning paths, each specified by its starting vertex. Label the three triangles in an ordered join by $\mathbb F_3$ and start each at one of the decoded trits. This realizes a bijection from the Paley translation classes to the 27 paths of that join. The multiplier $x\mapsto2x$ corresponds to simultaneous rotation of the three triangles. [Earlier sevenfold Hamilton-orbit counts](../chanpak_63_group_actions_20261129/GROUPS.md)

**Sharp coordinate costs.** Three ternary queries are necessary by cardinality. No three fixed step positions suffice: among the 20 possible triples of positions, four projections have size 18, ten have size 21 and six have size 24. The first four positions distinguish all 27 words. For an ordered join of $k$ Paley tournaments, factor out the independent translations on its components. Its normalized path set is a Cartesian product, so the optimal worst-case number of adaptive single-step reads is $3k$, while fixed single-step reads require exactly $4k$. Fewer than four fixed positions in any component leave a pair indistinguishable even when all other components are known. This gives an unbounded separation in the native step coordinates.

**Symmetry boundary.** At these particular counts, divisibility by seven distinguishes two mechanisms. The existing low-window theorem says an order-seven automorphism below height $3\cdot175$ forces one circulant seven-site component and transitive padding. The two possible circulants have heights 175 and 189. Thus every tournament at 217 or 231 lacks order-seven symmetry. In fact every height-217 tournament is rigid: an automorphism group acts freely on its Hamiltonian paths, and the remaining possible prime 31 is excluded by the cyclic-orbit bound at primes at least eleven. The analogous bound rules out 11 at height 231, leaving only groups of order one or three. Both occur there: the displayed square gives a rigid example, and adjoining a directed triangle to a 77-path tournament gives order three (the same bounds rule out 7 and 11 at 77). A seven-vertex witness for 77 is supplied by the replay. [Low-window and cyclic-orbit bounds](../chanpak_63_group_actions_20261129/GROUPS.md) · [First rotational septuple of a prime](../chanpak_first_geometric_seven_20261114/PROOF.md)

Run `python3 -B triple_check.py` in this directory. The [replay](triple_check.py) uses subset dynamic programming for heights, literal vertex orders for the simultaneous path intersections, and the finite-field step test for the decoder.
