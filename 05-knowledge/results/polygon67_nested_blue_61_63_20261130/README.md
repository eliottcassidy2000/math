# The 67-gon and the 61/63 split: rotation, reflection and a common blue cut

2026-11-30. **PROVED** for the cyclic binary filter, the nested Paley cycles, and the support/spectrum distinctions; **FINITE-EXACT** for the complete pocket table. The inherited degree-57 results remain conditional. This does not identify polygon length with an ordinary Hamiltonian-path count.

## 1. Three rings, three binary rotations

The [67-gon unit retraction](../hexacontaheptagon_cyclotomic_paley_20261129/README.md) distinguishes two graphs on the same labels: a unit-edge ring, and its Paley tournament completion using all directed square steps. In the complex point field \(\mathbb Q(\zeta_{67})\) the first has odd girth 67 even after allowing every point of the field; its circular chromatic number is \(67/33\). The same prime-ring argument gives \(61\) and \(61/30\) for \(\mathbb Q(\zeta_{61})\). It cannot be copied at \(63\): \(\mathbb Q(\zeta_{63})\) already contains the complex unit equilateral triangle \(\{0,1,1+\zeta_3\}\). In that embedded field the unit odd girth is 3, not 63.

For primitive odd-order roots in characteristic two, write \(L_r=\min\{k>0:2^k\equiv\pm1\bmod r\}\). The ordinary rotation field has degree \(\operatorname{ord}_r(2)\); the chord \(\xi+\xi^{-1}\) has degree \(L_r\). Indeed equality of two chord values means the corresponding roots satisfy the same quadratic \(x^2-(\xi+\xi^{-1})x+1\), hence are equal or inverse. The exact modular receipts are
\[
\begin{array}{c|c|c|c}
r & \operatorname{ord}_r(2)&\text{first signed return}&\text{primitive chord factor degrees mod 2}\\\hline
61&60&2^{30}=-1&30\\
63&6&2^6=+1&6,\ 6,\ 6\\
67&66&2^{33}=-1&33
\end{array}
\]
Here the factor counts use \(\varphi(r)/2\) distinct chord values; at 63 there are 18. Neither 61-gon nor 67-gon chord trace decomposes into smaller binary factors. At 63 inverse pairing does **not** halve a Frobenius orbit: it pairs different orbits. This updates the earlier [integral torus-knot rotation](../frozen_flow_torus_knots_prime_codes_20261130/README.md) and [cubic phase tower](../cyclotomic_depth_towers_20261004.md) without identifying those modules. Over characteristic zero the chord-field degrees are \(30,18,33\), respectively, which already obstruct straightedge-and-compass construction; there is no new nonconstructibility claim.

## 2. The same halving parity decides whether an arrow can be oriented

For a \(0/1\) circulant adjacency on \(\mathbb Z/r\), use the binary symbol \(F(z)=\sum_j f_j z^j\) modulo \(z^r-1\), with no loops (\(f_0=0\)). Squaring simply moves the coefficient at \(j\) to \(2j\). Thus the binary quadratic \(A^2+A=I+J\) is the rule
\[
 f_{2j}=1-f_j \quad (j\ne0).
\]
On both \(\mathbb Z/61\) and \(\mathbb Z/67\) there is one orbit of nonzero steps, and there are exactly two solutions, obtained by alternating on the doubling orbit. They are the quadratic-residue and nonresidue steps. Inversion \(-j\) is reached after **30** moves at 61, so the bits agree at opposite steps: both solutions are undirected graphs. At 67 inversion takes **33** moves, so the bits disagree: both are tournaments, exactly Paley and its converse for the specified cyclic ordering. This works generally at a prime where 2 is primitive. The same binary equation produces symmetric adjacency or oriented adjacency according to the parity of the first inverse chord return.

One can also recover **why 63 cannot use the same doubly regular rotation**. For a doubly regular tournament of order \(r\), outdegree is \((r-1)/2\), and distinct vertices have \((r-3)/4\) common out-neighbors (see [Reid and Brown](https://www.sciencedirect.com/science/article/pii/0097316572900982)). Thus
\[
 AA^\top=\tfrac{r+1}{4}I+\tfrac{r-3}{4}J,\qquad A+A^\top=J-I.
\]
At 63 these equations give \(A^2+A=0\) modulo two, not \(I+J\). For cyclic steps this means \(f_{2j}=f_j\). But step 21 doubles to 42, its negative; a tournament must choose exactly one. Hence **no cyclically invariant 63-vertex tournament is doubly regular**. More generally at orders \(r\equiv7\bmod8\), the binary idempotence condition can coexist with a cyclic tournament exactly when no nonzero doubling orbit contains its negative: choose one orbit in each inverse pair. This is a criterion for the binary necessary condition, not a sufficiency criterion for integer double regularity.

The obstruction genuinely concerns the order-63 rotation, not existence of doubly regular tournaments at that size. A noncyclic doubly regular tournament on 63 vertices is obtained by six skew-Hadamard doublings from \([1]\). If \(H+H^\top=2I\) and \(HH^\top=sI\), then
\[
 \begin{pmatrix}H&H\\-H^\top&H^\top\end{pmatrix}
\]
has the corresponding identities at order \(2s\), by block multiplication. Normalize the first row to all \(+1\) by simultaneous diagonal sign changes, delete its row and column, and read positive off-diagonal entries as arcs. The lower square block has row sums 1 and skew part \(S\) with \(SS^\top=63I-J\); the resulting orientation has degree 31 and 15 common out-neighbors per pair. The replay checks these counts literally. It cannot have an automorphism that is a 63-cycle, by the preceding obstruction.

## 3. A real 61, 63, 65, 67 tower with the same blue cut

Return to the Paley tournament on the 67-gon labels. Its square steps include \(1,4,6,-2,-3\) and exclude \(2,3,5,7,8\). Keep the whole directed return path
\[
 8\to9\to\cdots\to66\to0
\]
fixed, and change only the forward path from 0 to 8 (within the first nine sites):

| Cycle length | Replacement path \(0\rightsquigarrow8\) | New mirror-pair sites |
|---:|---|---|
| 61 | \(0,4,8\) | base |
| 63 | \(0,6,4,2,8\) | \(2,6\) |
| 65 | \(0,6,7,4,1,2,8\) | \(1,7\) |
| 67 | \(0,1,2,3,4,5,6,7,8\) | \(3,5\) |

The vertex supports are strictly nested. The same anti-involution \(x\mapsto8-x\bmod67\) fixes all four supports and reflects each chosen cycle. It swaps 37 with 38; cutting the common directed edge \(37\to38\) turns each of the four cycles into a **blue Hamiltonian frame on its own support**. The cut is part of the actual graph, not a matched numeral. These are induced subtournaments of the one Paley tournament. The tower changes order, so it is not a path in any one fixed-size metagraph.

There is a useful asymmetry in how 61 and 63 are reached. Along the original perimeter order, simply deleting vertices to get 61 can use two forward jumps of length 4. To get 63 by deletion alone, the four omitted sites would have to be grouped into jumps of lengths 2 through 5. Of these only 4 is allowed, and each such jump removes three sites, so 63 is impossible by perimeter deletion alone. The pocket reroutes through backward steps, which adds precisely what is missing. A consecutive pocket shared by the 61 and 63 constructions cannot be smaller than \(0,\ldots,8\): giving up six vertices first needs boundary distance at least seven, and at distance seven the only candidate is the forbidden direct step 7.

The complete anchored pocket allows lengths 61 through 67. Its path counts in that order are \(1,5,13,29,60,58,33\); reflection fixes \(1,1,1,3,2,4,3\) of them. They are counts of replacement paths (or cycles with this particular outside return), not all cycles or paths of the Paley tournament. The raw complex unit-distance graph gives none of the short odd cycles; it is the tournament completion by extra arrows that creates them. Compare the conditional [degree-57 common-57-support cycle dial](../moore_cycle_dictionary_57_61_63_20261130/README.md): the shared construction is the retained boundary and a changed local route, not a proof transferring a Paley cycle to a Moore graph.

## 4. The actual count-61/63 move measures something else, and the spectrum notices

The [all-height-63 core classification](../moore_chanpak_gap63_core_exit_20261129/README.md) gives exactly one physical \(63\to61\) arc flip from each height-63 tournament and no \(63\to65\) flip. Within the eight-vertex core, this 63-to-61 flip changes cyclic triangle count from 8 to 7; converse and singleton padding do not affect those counts. Therefore every such one-arc flip changes \(\operatorname{tr}(A^3)\) by \(-3\), and is **not** adjacency-cospectral. This is unlike the literal [67-to-73 cospectral arc flip](../affine_moore_spectral_limits_chanpak67_20261130/README.md).

In short: the polygon tells us how the reflection pairs phases; the Paley completion makes nested reflected cycle supports; and the ordinary Chan–Pak move changes a specific primitive cycle contribution on a much smaller core. Keeping the length, support and marked cut separates those three readings.

Run python3 replay.py or python3 -O replay.py. The certificate checks the three doubling clocks, both cyclic binary step rules, the constructed 63-site doubly regular tournament, all anchored pocket paths, the nested supports and reflected cuts, and the literal path and directed-triangle counts at the old 63-to-61 flip.
