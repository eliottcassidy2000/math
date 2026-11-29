# A complete return-orbit grammar for trades on three branches

**PROVED, conditional on a Moore endpoint.** In a diameter-two Moore graph of degree \(d\ge3\), choose a root and three of its leaf branches \(A,B,C\). Keep every matching except the three between these branches. The matching around \(A\to B\to C\to A\) gives a fixed-point-free return permutation \(\sigma\) on the \(d-1\) sheets of \(A\). All triangle-free replacements of the three matchings, and their exact square counts, factor independently over the orbits of \(\sigma\).

| Length \(\ell\) | Strips changed on this orbit | Choices | New squares |
|---|---|---|---|
| Any | None | 1 | 0 |
| 2 | Two | 3 | \(2\ell(d-3)\) |
| \(\ge3\) | Two | 3 | \((2d-5)\ell\) |
| \(\ge3\) | Three | 1 | \(3(d-2)\ell\) |

Thus if \(a\) orbits have length two and \(b\) have length greater than two there are exactly \(4^a5^b\) boards, including the original, with this choice of root and branches. Every trade preserves the marked disjoint-pair count and avoids disjoint triples. The case with only two globally changed matchings agrees with the [two-strip endpoint formula](ENDPOINT.md).

**Proof.** For each sheet \(x\) of \(A\), a possible new neighbor in \(B\) is its original neighbor or the end of its old two-step route through \(C\). Every other candidate already has a unique two-step route through an unchanged exterior branch, which would make a triangle. On the whole strip these two bijections give a union of alternating cycles. A perfect matching selected from their union must choose an entire parity class on every cycle.

Identify sheets on all three branches so that \(A\to B\) and \(B\to C\) are the identity, and \(C\to A\) is \(\sigma\). The detour alternatives on the same strips are \(\sigma^{-1},\sigma^{-1},1\). Each alternating cycle therefore corresponds to exactly one \(\sigma\)-orbit. On that orbit the new return after changing \(k\) of the three strips is \(\sigma^{1-k}\). Fixed points are precisely the internal triangles, and outside triangles are excluded by the original uniqueness of the midpoint. For \(\ell\ge2\), the exponent \(1-k\) vanishes modulo \(\ell\) exactly at \(k=1\), and also at \(k=3\) when \(\ell=2\). This gives the choices in the table.

For the square count take any added edge \(uv\) joining branches \(A,B\), with old common neighbor \(w\) in \(C\). In the original graph the neighbors of \(u\) other than \(w\) match bijectively to the neighbors of \(v\) other than \(w\) along edges. Each first neighbor is nonadjacent to \(v\), hence has exactly one common neighbor with \(v\), and this cannot be \(w\) by girth. This gives \(d-1\) old three-step routes. The routes using the heads of \(A,B\) are distinct, and both lose their old direct edge on the \(AB\) strip. Every remaining route has its two interior vertices on exterior branches. Indeed the original \(B\)-neighbor of \(u\) routes to \(v\) through their common head, and likewise at the other end. The only possible \(C\)-neighbor is \(w\), already excluded. Thus exactly \(d-3\) squares use the added edge and only unchanged edges otherwise.

A square cannot have opposite added edges, since it would be entirely inside the three branches. Those branches form a disjoint union of cyclic covers of the branch triangle, all of lengths divisible by three. For two incident added edges, by cyclic symmetry take their center at \(A_x\). Their outer endpoints are \(B_{\sigma^{-1}x},C_x\). They were nonadjacent and their unique old common neighbor lies in \(A\) precisely when \(\sigma^2x=x\). In that case any completing square would be internal, which is impossible. Otherwise the common neighbor is exterior and its two edges survive. So for \(\ell>2\) each pair of switched strips gives exactly \(\ell\) additional squares with adjacent added edges. Together the two cases yield
\[
      k\ell(d-3)+\binom{k}{2}\ell\,\boldsymbol1_{\ell>2}.
\]

**Degree 57.** An individual return orbit offers a 216-square two-strip trade when \(\ell=2\), or a \(109\ell\)-square two-strip and a \(165\ell\)-square three-strip trade when \(\ell>2\). If all three strips in the branch triangle must change, every nonidentity trade creates **at least 432 squares**. Equality requires two different two-sheet orbits with different choices of the switched pair. A change of all three strips in a single orbit requires at least **495** squares. These bounds apply to the three edges of a specified branch triangle. Other supports on three strips, such as stars, have their own constraints.

The three-strip, one-orbit case also measures an existing obstruction to two-neighbor closure. Write \(P\) for the number of induced Petersen graphs, \(P_y\) for the number containing root \(y\). Over all branch triples at \(y\), the number of sheets on long orbits is \(56\binom{57}{3}-2P_y\): a two-sheet orbit corresponds to an induced Petersen containing the root. Summing \(165\ell\) over all choices of root, unordered triple and long orbit gives
\[
    165\!\left[3250\cdot56\binom{57}{3}-20P\right]
      =3300(266266000-P).
\]
This is **55 times the total number of heptagon witnesses** of the earlier deficit theorem. There exists a single-orbit full three-strip detour precisely when some independent triple percolates under two-neighbor closure. This does not decide whether the maximum possible \(P\) is attained, or whether the graph exists. [Heptagon witnesses and the Petersen deficit](../moore_heptagon_petersen_deficit_20261127/README.md) · [Ibrahim, LaFayette and McCall on percolating triples](https://ajc.maths.uq.edu.au/pdf/93/ajc_v93_p060.pdf)

**FINITE-EXACT.** At one Petersen root the four candidates surviving the triangle check all have zero squares. At one Hoffman–Singleton root, counting a board with its choice of branch triple, the square-count histogram is \(0:35,16:315,32:945,48:945\). Every triple in these small examples has only two-sheet orbits, so they exercise precisely the short-orbit cases. The [replay](triangle_strips.py) enumerates all eight binary strip choices on every orbit, tests triangles and counts physical graph squares by codegrees. Run `python3 -B triangle_strips.py` in this directory.

The marked dynamical pair at \(c=-71/48\) has the same order-two return after three steps that obstructs changing all three strips on a two-sheet orbit. In both models one records the permutation of the returning sheet before passing to its unmarked orbit. On the board the permissible substitutions then follow from the powers \(1-k\) of this permutation. [Stoll's six-cycle and the repeated-separation classification](DYNAMICS.md)
