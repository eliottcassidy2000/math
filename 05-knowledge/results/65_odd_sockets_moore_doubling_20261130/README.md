# What 65 odd sockets can hide: converse folds, Gaussian marks, and Moore pairs

**Proved:** two actual tournament fibres with the same count and different blue/black data; a complete parity constraint on mixed singleton/doubled address folds; and a perfect-matching theorem for complete doubling. No degree-57 Moore graph, actual involution, or Chan–Pak conclusion is claimed.

## 1. An actual 65 in the tournament metagraph, not just \(3250/50\)

In the ordinary directed-path presentation chart, a tournament \(T\) has \(H(T)/|\mathrm{Aut}(T)|\) sockets. The [frame dictionary](../tournament_frame_switch_modular_tiles_20261130/README.md) distinguishes a Hamilton-path total from the size of its tiling fibre. The axis reflection \(\tau\) takes the converse; the physical tile complement \(\phi\) supplies the lines. A socket is blue if it is axis-fixed, and its tile mate has the same color. These two involutions must not be substituted for each other.

* **A self-converse 65 with nine blue sockets.** Let \(E_8\) be the ordered tournament with only the long endpoint arc reversed. It is rigid: only two score classes have repeated scores and each is a pair, so an odd-order automorphism group fixes them too. The increasing Hamilton path is one presentation. Every other path uniquely reads the increasing members of \(S\subseteq\{2,\dots,7\}\), then \(8,1\), then the increasing complement. This gives \(1+2^6=65\). Reversal of the order, as an anti-automorphism, sends \(S\) to \(9-(\{2,\dots,7\}\setminus S)\) and fixes the increasing path. The six labels come in three mirror pairs; a fixed \(S\) takes one label from each. Thus \(65=9+56\) as **blue plus black sockets**, not as a disjoint sum of two tournament classes. More generally this construction at even order \(n\ge4\) has \(2^{n-2}+1\) sockets and \(2^{(n-2)/2}+1\) blue ones.
* **An actual converse pair \(65+65=130\) with no blue sockets.** On seven vertices, the outgoing row masks \((54,108,120,113,98,64,1)\), with positions numbered from zero, give 65 Hamilton paths by subset DP. Its sorted scores are \((1,1,3,4,4,4,4)\), not invariant under complement about 3. It is rigid: in the score-four block the four internal scores are \(1,1,2,2\), so each pair is fixed by odd order; the other score classes have size one or two. Neither class has an axis-fixed presentation and the merged 130 sockets are all black. The replay additionally verifies that neither example has a tile-complement line internal to its stated node (including both classes for the merged node). Thus a mate under \(\tau\) is not a line under \(\phi\).

These add two physical color readings to the [61/63/65 class census](../chanpak_fibers_to_73_and_collatz_triple_codes_20261126/README.md): counts 61 and 65 already occur at seven, 63 first at eight, and its rigid converse pair gives a true 126-socket node. The older Collatz chain \(65\to49\to37\to7\) (odd-accelerated convention) is a real reason not to close the realizable count set under ordinary Collatz descent.

**What survives in the extended superset?** Start with any number of disjoint labelled socket sets, pair all sockets and color each pair. Loops use two sockets. For any union of nodes, the number of boundary lines is congruent to its socket budget mod 2, and this holds separately for each color using that color's socket count. Keeping the lines with multiplicity and merging two odd nodes therefore gives an even boundary budget, without telling whether its blue budget is odd or even. If a color-preserving involution acts freely on sockets over a paired node, the quotient of the sockets over that merged node has the original odd size. An invariant perfect matching can pair two involution-orbits in parallel or crossed fashion, or take the two sockets of one orbit as a vertical line. This follows by tracing the involution of one paired socket. Deleting duplicate lines or forgetting which lines are vertical changes the measured count. This is a refinement of the [two-colour socket model](../compatible_elliptic_copies_odd_socket_20261130/README.md); these abstract pairings need not be tournament presentations.

## 2. Other exact appearances of 65

* \(65=5\cdot13=1^2+8^2=4^2+7^2\) gives the two primitive right triangles \((16,63,65)\) and \((33,56,65)\). The [October Gaussian allocation theorem](../endpoint_pythagorean_fibers_20261019.md) matches their two shapes to complementary subsets of two primes in the **four-vertex** endpoint tournament. Explicitly \((2+i)(3-2i)=8-i\) and \((2+i)(3+2i)=4+7i\); the four ordered conjugation choices divide into two global-conjugate pairs. The four roots of \(-1\bmod65\) are \(\pm8,\pm18\). The two triples record both 63 and 56, but the 56 black sockets of \(E_8\) arise from the independent mirror count in section 1. There is no claimed map from each black socket to one unit of the leg 56.
* At Cullen/Woodall index four the values are \(4\cdot2^4\pm1=65,63\). More generally let \(q=n2^n\). The pair \((q-1,q+1)\) is the odd leg and hypotenuse of an integral primitive right triangle with positive even leg exactly when \(q\) is a square: their squared difference is \(4q\), and the two odd entries are coprime. This happens exactly at positive even-square indices \(n=(2j)^2\): odd \(n\) has odd valuation at 2, and even \(n\) has the same squareclass as its odd part and its own valuation at 2. The first such index is four. This is not an infinitude argument for either prime family.
* The [Cullen/Woodall square-condition calculation](../cullen_woodall_rank_three_20261130/SQUARES.md) uses those same values to generate \(\mathbb Q(\sqrt{65},\sqrt7)\), with exactly four rational quadratic-character contributions of ranks \(0,1,2,1\) for \(1,7,65,455\). Unlike the Gaussian allocation, these character pieces are not equal by conjugation. In the [Fano extension](../fano_multiquadratic_twist_tomography_20261130/README.md), the heavier lines meet at the 65 character. The bridge is keeping characters separate rather than replacing a sum of ranks by a count of summands.
* A [degree-57 equal address](../120_symmetry_and_fifty_moore_addresses_20261130/README.md) has 65 **sites**. If ordinary graph edges are lines, there are instead \(65\cdot57=3705\) **incidence sockets** there. Both are odd. Neither count makes the sites a cyclic group of order 65; the absence of an order-65 Moore automorphism is an established separate restriction. [Mačaj–Širáň, Lemma 15 and Proposition 8](https://www.sciencedirect.com/science/article/pii/S0024379509003735)

## 3. The actual odd/doubled split in the Moore quotient

Retain the symmetric neighbor-count matrix \(B\) on 50 equal addresses of size 65. Its hypothesized equitable lift requires
\[
B\mathbf1=57\mathbf1,\qquad B^2+B=56I+65J.
\]
Its diagonal \(e_i\) is even and in \(\{0,2,4,6\}\) for a geometric lift, as proved in the [previous 50-address note](../120_symmetry_and_fifty_moore_addresses_20261130/README.md). An address permutation need **not** lift to vertices. Suppose such a permutation \(\tau\) commutes with \(B\), fixes \(s\) addresses and exchanges \(t\) pairs (\(s+2t=50\)). After grouping fixed, first and second shores of the pairs,
\[
B=\begin{pmatrix}A&D&D\\D^{\mathsf T}&U&V\\ D^{\mathsf T}&V&U\end{pmatrix},
\qquad E=U+V,\quad Q=U-V.
\]
The merged nodes have sizes 65 and 130 respectively. The equitable merged table is \(C=\left(\begin{smallmatrix}A&2D\\D^{\mathsf T}&E\end{smallmatrix}\right)\). The doubled block on top is not a convention about colors; it is forced by counting both destinations. The Moore equation gives
\[
\begin{aligned}
A^2+A+2DD^{\mathsf T}&=56I+65J,\\
E^2+E+2D^{\mathsf T}D&=56I+130J,\\
AD+DE+D&=65J,\qquad Q^2+Q=56I .
\end{aligned}
\]
The first three identities remain necessary for **any** equitable fusion into sizes 65 and 130; only the last needs the involution on the original table. This separates merging from symmetry.

Over \(\mathbb F_2\), \(A\) is the old binary Moore screen \(A^2+A=J\) with even diagonal, while \(E\) is a symmetric projection \(E^2=E\). Write \(\rho=\mathrm{rank}_{2}A\), \(\eta=\mathrm{rank}_{2}E\), and \(W=\mathrm{im}(A+J)\). If \(s>0\), the last remaining cross condition mod 2 is completely solvable for fixed \(A,E\). For \(y\in\ker E\) one needs \(Dy\in W\) with \(\mathbf1^{\mathsf T}Dy=\mathbf1^{\mathsf T}y\); for \(y\in\mathrm{im}E\) one needs \(Dy=(\mathbf1^{\mathsf T}y)\mathbf1+w\), \(w\in W^\perp\). Indeed \(A\) acts by \(I+J\) on \(W\) and by zero on its orthogonal complement, and \(A+I\) acts by \(J\) and \(I\) respectively. The sum functional on \(W\) is onto since \(W\) is nondegenerate and contains nonzero \(\mathbf1\). Choose linear maps on a basis of the two \(E\)-spaces to obtain exactly
\[
 2^{(\rho-1)(t-\eta)+(s-\rho)\eta}
\]
cross tables mod 2. The coarse row parity on merged nodes follows: \(D^{\mathsf T}\mathbf1=(I+E)\mathbf1\). This realizes the mixed binary equations, **not** a feasible integer table or graph. It gives an explicit next search stage after the generic socket count.

### An exact place where doubling forces physical lines

Let \(a\) be the multiplicity of the eigenvalue 7 for \(B\). The invariant plus block has spectrum \(57,7,-8\) and reduces mod 2 to a block triangular matrix with diagonal \(A,E\). The generalized multiplicity at 1 in \(A\) equals \(\rho\) by the projection formula; the multiplicity for \(E\) is \(\eta\). Thus the plus block has \(\rho+\eta-1\) copies of 7. The anti block \(Q\equiv E\bmod2\) has \(\eta\) copies. Hence
\[
 a=\rho+2\eta-1,\qquad
 \mathrm{tr}(A)+2\,\mathrm{tr}(V)=50+15\rho-8s .
\]
The second identity subtracts the plus and anti traces. It is the quotient-level instance of the principle in [Ishida's trace-rank paper](https://arxiv.org/abs/2606.29183), proved here directly by reduction of the two characteristic polynomials.

**If all fifty addresses are paired**, \(s=0\), so \(\mathrm{tr}V=25\). Also \(E\mathbf1=57\mathbf1\) and \(E^2=E\bmod2\) force its diagonals odd. As \(U_{ii}\) is even, each \(V_{ii}\) is an odd nonnegative integer, so each equals **exactly one**. In any actual equitable graph over this table, the two 65-site cells in each pair must therefore be joined by a perfect matching of exactly 65 lines, not merely an odd number. If we color just those mate interfaces blue, each original address has 65 blue and \(65\cdot56=3640\) black incidence sockets, and each merged 130-site node contains exactly 65 internal blue lines. This is a *defined graph coloring*, not a claim that these are tournament blue lines.

For a different extreme, if just one address pair is exchanged (\(s=48\)), its two cells have equal internal degree \(e\), and \(Q=(e-v)\) equals 7 or \(-8\), where \(v\) is the valency to its mate. Since \(e\le6\) and any off-diagonal valency is at most 8 (by the row's \(b(b-1)\) budget), necessarily \(e=0,v=8\). Its remaining 48 neighbors in the quotient row have weights summing to 49 and factorial-square budget 8, so the only weight multisets are \(2^4,1^{41},0^3\) and \(3,2,1^{44},0^2\), where exponents denote repetitions. In a mixed chart the mate need not be represented by one matching. More generally \(V_{ii}\equiv 1+\sum_f D_{fi}\bmod2\); contacts to fixed addresses can change the blue parity.

Finally an involution on all addresses, even if it passes these tests, cannot be interpreted as a **fixed-point-free involution of a Moore graph** realizing the table. In such a lift every moved vertex would be adjacent to its mate, since a nonadjacent pair's unique common neighbor would be fixed. Any extra edge between two mate pairs then creates a square together with its image and the two mate edges. Thus a geometric fixed-point-free lift is impossible at degree \(57>1\), even by this elementary argument. Ishida proves the stronger statement covering involutions with fixed vertices. A parity fold, a matching, and an actual deck symmetry are three different levels of information.

## Replay

Run node verify.js. It checks the Hamiltonian presentations, both reflections, and absence of internal tile-complement lines for the displayed classes. It also verifies the modular cross counts by exhaustive small enumeration, the two singleton-pair row inventories, and the Gaussian and Cullen boundary examples. The matrix and graph statements are proved above at full size, not inferred from a synthetic Moore witness.
