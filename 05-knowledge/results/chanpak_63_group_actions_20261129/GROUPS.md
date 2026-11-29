# Seven as a factor, seven as a symmetry, and a reverse group construction

All tournaments with 63 Hamiltonian paths are rigid. At 189 the same multiplicative chain first supports an automorphism of order seven. From 189 onward each height on that chain has two tournaments of the same order whose numbers of path orbits differ by a factor of seven. Group actions also impose rigidity at each of the four requested heights 11, 13, 23 and 25.

## The least height supported by a permutation action

**PROVED.** Let a finite group act on a finite set faithfully through its permutation image \(G\). A \(G\)-invariant tournament exists precisely when \(|G|\) is odd. For even order, an involution exchanges the ends of at least one pair. For odd order, each orbit of unordered vertex pairs admits two possible invariant orientations, chosen independently: no group element can interchange the endpoints of a preserved pair. This generalizes the [regular-action calculation, THM-3447](../../../01-canon/theorems/THM-3447-regular-group-orbit-tournament-parity-and-involution-ties.md).

For each vertex orbit \(B\), let \(m(B)\) be the least Hamiltonian-path count among invariant orientations of its internal pairs. The exact minimum on the full action is
\[
                         \prod_B m(B).
\]
Equality holds precisely for ordered joins of individually minimizing orbit tournaments. Indeed every orbit tournament is vertex-transitive and hence strong, allowing singletons as strong components. In the positive odd-cycle expansion for the path count, retaining exactly the packings internal to the separate orbits gives the product of their individual heights. A directed triangle meeting two or more orbits makes the inequality strict. In the absence of mixed triangles, a vertex outside a strong orbit must see it uniformly: if it beats a nonempty proper subset, strong connectivity gives an arc from that subset to its complement and a mixed triangle. Applying this to each orbit gives uniform inter-orbit comparisons, and their quotient must be transitive. Conversely any ordering of independently minimizing orbits realizes the product. [Grinberg–Stanley, Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569)

**PROVED.** For an odd prime \(p\), let \(b_p\) be the least height of a circulant on \(\mathbb Z/p\). If \(T\) has an automorphism of order \(p\) and \(H(T)<3b_p\), then \(T\) consists of one \(p\)-circulant with any number of singleton strong components on either side. In particular the only heights in this window are heights of the circulants themselves that fall in the window. A permutation of order \(p\) has one or more \(p\)-cycles and fixes every other vertex. Two moved orbits force \(H\ge b_p^2\ge3b_p\) by the product bound. With a single moved orbit \(B\), every remaining vertex sees it uniformly. Replace it by a single vertex to get \(Q\). Each Hamilton path of \(Q\) admits \(H(B)\) expansions, so \(H(T)\ge H(Q)H(B)\). If \(Q\) is nontransitive, its directed triangle gives \(H(Q)\ge3\). Otherwise all paths traverse \(B\) once and the count is exactly \(H(B)\).

## Prime, prime-square, and prime-cube heights force rigidity

**PROVED.** For every prime \(p\ge5\), if \(H(T)\in\{p,p^2,p^3\}\), then \(\operatorname{Aut}(T)=1\). The first-power case is inherited. Automorphisms act freely on full ordered paths, so the only possible prime in a nontrivial automorphism group is \(p\). [Prime-height rigidity and the one-triangle orbit bound](../chanpak_waves_20261113/README.md)

For \(p\ge11\), the directed triangles in one moved orbit alone give a height exceeding \(p^3\). Regularity gives \(c=p(p^2-1)/24\) cyclic triples (subtract the triples with a dominant vertex). Vertex transitivity gives \(r=3c/p\) through every vertex. There are at least \(\binom c2-p\binom r2\) disjoint triangle pairs, by subtracting all intersecting pairs with possible overcount. The empty packing, triangles, and disjoint pairs therefore give
\[
 H(T)\ge 1+2c+4\left(\binom c2-p\binom r2\right)
 =1+\frac{p(p-9)(p^2-1)^2}{288}+\frac{p(p^2-1)}4.
\]
This gives 1431 at \(p=11\), exceeding 1331. Dividing each of the two nonconstant terms by \(p^3\) gives functions increasing for \(p\ge11\). Their sum alone already exceeds one at 11.

For \(p=7\) the eight inverse half-sets yield just the carousel (height 175, six sets) and Paley (height 189, two sets). Multiplication of the steps by a nonzero residue gives the indicated isomorphisms, and the path counts have independent prior certificates. The theorem above classifies **every** tournament with sevenfold symmetry and height below 525. Neither 7, 49 nor 343 is among the two allowed heights. [Carousel and Paley controls](../session101_denominator_connections_20261029/tournaments/TOURNAMENT_AND_FACE_CONTROLS.md)

For \(p=5\), the four half-sets are all isomorphic, of height 15. Two moving orbits force \(H\ge225>125\). With a single moved orbit, it is a module in the whole tournament. The numbers of ordered covers of that module by one through five nonempty paths are
\[
                    (15,90,210,240,120).
\]
Every host path splits into maximal runs on the module. Each compatible outside word with \(k\) runs contributes the corresponding ordered cover count. Thus every such height is divisible by 15, excluding 5, 25, and 125. The finite coefficients are reproduced by permuting five vertices and cutting at every descent and at any subset of ascents. [THM-3121, path-cover substitution](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md)

In particular all realizers at 11, 13, 23, 25 and 61 are rigid, regardless of size. There is an additional, unrestricted statement for any proposed unit crossing. The common subgroup preserving both endpoints of an arc flip with counts \(E-1,E+1\), for even \(E\), acts freely on both path sets. Its order divides their gcd, which is one. The setwise stabilizer also fixes each side since their heights differ. A symmetric construction can organize the endpoints before completing their orientations.

## Two perpetual realizations of the seven ray

**PROVED with finite-exact bases.** The known two strong cores of count 63 are converse eight-vertex tournaments, each with a unique directed Hamiltonian cycle. Its automorphism group injects into the rotations of this eight-cycle and has odd order, hence is trivial. All other vertices of a count-63 tournament are singleton strong components, individually fixed by the ordered component decomposition. Consequently 63 is attained exclusively by rigid tournaments. This gives a short reason for the inherited rigidity census. [Full 63 classification and physical exits](../moore_chanpak_gap63_core_exit_20261129/README.md)

On the ray \(7\cdot3^j\), the first sevenfold symmetry is at \(j=3\), realized by Paley7. For every \(j\ge3\) take the following two ordered joins.

| Construction | Height | Automorphism order | Hamilton paths modulo automorphisms |
|---|---:|---:|---:|
| A rigid 63 core and \(j-2\) directed triangles | \(7\cdot3^j\) | \(3^{j-2}\) | 63 |
| Paley7 and \(j-3\) directed triangles | \(7\cdot3^j\) | \(7\cdot3^{j-2}\) | 9 |

Every automorphism fixes each strong component setwise, so group orders multiply even when components repeat. Add four singleton components to the Paley construction to put both tournaments at order \(3j+2\). For odd \(j\), place half the triangles and two singleton components symmetrically on each side of Paley7. The quotient of its path set by automorphisms still has nine elements, of which **three** are fixed by path reflection. This follows because the added components each have just one path flag and occur in reflected pairs. The eight-site core on the other side has a distinct converse, so its join has no converse isomorphism. The Paley flag involution is isomorphic to that of the three-blue five-site nine with torsion label \(C_2\times C_2\). Both have three singletons and three exchanged pairs. This is an isomorphism of sets with involution. Many bijections realize it. [Five-site extension test](../torsion_24_prime_graphs_20261129/MOON.md)

**PROVED with finite coefficients.** There is also an equivariant seven-arc exchange. Keep the steps 1,2 on \(\mathbb Z/7\) and reverse the entire orbit of step 3, passing from the carousel to Paley7. Their ordered nonempty path-cover vectors are respectively
\[
     (175,1638,6678,15120,20160,15120,5040),\quad
     (189,1638,6678,15120,20160,15120,5040).
\]
Thus in *every* tournament host containing this seven-vertex module, the seven-edge reversal changes the height by exactly \(14H(Q)\), where \(Q\) replaces the module by a single site. Runs of multiplicity two or more cancel, and the single-run words are precisely the paths of \(Q\). This reverses a full orbit and preserves the sevenfold action. Reversing a single orbit edge at the start changes 175 to 151 (loss 24). The last edge changes 159 to 189 (gain 30). In particular sequentially reversing the seven differences cannot produce seven gains of two.

## A reconstruction polynomial from the permutation action

**PROVED.** Fix a concrete odd subgroup \(G\le S_n\). Write \(d\) for its number of orbits of unordered pairs, and choose an orientation bit on each. Act also on all ordered lists of the \(n\) distinct vertices. In one orbit of lists, a representative path demands orientations for its adjacent pairs. Transport these to the \(d\) bits. Discard the orbit if the same bit receives contradictory demands. The partial assignment for a surviving orbit is independent of the representative. A family \(S\) of surviving list orbits is compatible if all its partial assignments agree wherever they overlap. Let \(r(S)\) be the number of bits they collectively specify. Then
\[
       F_G(z)=\sum_{S\ \mathrm{compatible}}2^{d-r(S)}(z-1)^{|S|}
              =\sum_{T:\,G\le\mathrm{Aut}(T)}z^{H(T)/|G|}.
\]
Indeed each compatible family extends to exactly \(2^{d-r(S)}\) orientations. For fixed \(T\), the action of \(G\) on its full ordered paths is free, and summing over subsets of the admitted orbits gives \((1+z-1)^{H(T)/|G|}\). This uses only bits and the adjacent-pair demands of permutation orbits.

For completeness the number of **unlabelled** tournaments by height with automorphism group conjugate to the specified permutation group \(G\) has polynomial
\[
  \frac{|G|}{|N_{S_n}(G)|}
  \sum_{K\ge G}\mu(G,K)F_K(z^{|K|}).
\]
Use subgroup-lattice Möbius inversion to select the exact labelled stabilizer. Every even subgroup contributes zero. Multiplying by the number of conjugates and dividing by the size of a labelled isomorphism orbit yields the prefactor. Summing over conjugacy classes of odd subgroups gives the entire height polynomial at order \(n\). This supplies a group-to-tournament reconstruction in principle. The orbit demands can be expensive to enumerate, even for the trivial group. The formula alone gives no theorem that a given coefficient is positive.

For \(C_3\) acting by a single 3-cycle on five sites, the reverse polynomial is \(12z+4z^5\). For \(C_5\) on five sites it is \(4z^3\). The replay compares compatible-family inclusion–exclusion with direct orientation completion, also controlling the trivial action at order four. It checks the two seven-site cover vectors, the reflection counts and the first and last physical exchanges. Run `python3 -B group_orbits.py` from this directory. [Replay](group_orbits.py)

## Every exponent-61 upper witness is rigid

**PROVED.** If an odd prime \(p\) divides the automorphism order of a tournament of height \(h\), then
\[
                      3^{\lceil p/7\rceil}\le h .
\]
Indeed select a directed triangle \(D\) in the regular tournament on a moved \(p\)-orbit. Each indexed translate in \(\mathbb Z/p\) intersects at most seven indexed translates, counting itself: their difference lies in \(D-D\), of size at most seven. Greedy selection therefore gives at least \(\lceil p/7\rceil\) vertex-disjoint triangles. Their subpackings alone contribute \(3^{\lceil p/7\rceil}\) paths by the positive odd-cycle expansion. For \(h=2^{60}(2^{61}-1)+1\), one has \(3^{76}\le h<3^{77}\). Thus every possible automorphism prime is at most 532. Exact Euclidean arithmetic gives \(\gcd(h,532!)=1\), excluding them all without factoring the 121-bit target. This is a necessary symmetry condition on any construction of the upper endpoint. The lower endpoint does have small prime factors.

## Strong centers and upper endpoints at 567 and 585

**FINITE-EXACT.** In the complete ordinary isomorphism census of strong tournaments of orders nine through twelve there is no single height-567 tournament with both a physical flip to 549 and a physical flip to 585. No strong height-585 tournament of these orders has a flip to a nonstrong height-567 tournament. The counts distinguish classes, with converses counted separately if nonisomorphic.

| Order | Strong classes through height 585 | Height 567 | At least one exit to 549 | At least one exit to 585 | Both | Height 585 |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 11,374 | 92 | 9 | 10 | 0 | 84 |
| 10 | 7,202 | 74 | 2 | 2 | 0 | 97 |
| 11 | 2,777 | 40 | 10 | 4 | 0 | 73 |
| 12 | 457 | 8 | 8 | 0 | 0 | 18 |

Begin at the recorded 191,536 nine-site classes. Every strong tournament of order at least four has a strong vertex deletion, and deleting a vertex cannot increase the path count by the path-insertion injection. Consequently extending each retained class in all nonconstant contact patterns and canonically labeling each child enumerates every strong tournament of height at most 585 at the next order. A nonconstant contact makes a child of a strong parent strong. At order thirteen the strong minimum is 625, beyond the height cutoff. [Moon's strong-subtournament theorem](https://doi.org/10.4153/CMB-1966-038-7) · [THM-4744, strong height inventory and Busch bound](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)

For one fixed orientation on vertex set \(V\), compute the numbers \(e_i(S)\) and \(s_i(S)\) of paths ending and starting at \(i\) on each nonempty induced set \(S\). The subset recurrence removes the last or first vertex. Put
\[
  W_{ij}=\sum_{i\in S,\ j\notin S} e_i(S)s_j(V\setminus S).
\]
This is the number of full permutations using a seam \(i,j\) and satisfying every arc requirement except possibly the seam. Reversing an existing \(i\to j\) changes the height by \(W_{ji}-W_{ij}\). Adding one vertex which beats exactly \(M\subset V\) gives height
\[
 \sum_{i\in M}s_i(V)+\sum_{i\notin M}e_i(V)
     +\sum_{i\notin M,\,j\in M}W_{ij}.
\]
The first two sums count paths starting or finishing at the new vertex. The last counts paths with two nonempty pieces. This evaluates every extension and every physical one-arc flip without rerunning the vertex-subset recurrence per edge. An SCC test on each downward flip at a strong height-585 class checks the second assertion.

From the repository root compile with C++17 and nauty (here installed by Homebrew). The four arguments select center, half-step to neighboring heights, height cutoff and final order. [Enumeration source](group_extensions.cpp)

~~~sh
c++ -std=c++17 -O3 -I/opt/homebrew/include -L/opt/homebrew/lib 05-knowledge/results/chanpak_63_group_actions_20261129/group_extensions.cpp -lnauty -o /tmp/chanpak-strong-extensions
gzip -dc 04-computation/experiments/sierpinski_ocf_20261022/ocf_n9.txt.gz | /tmp/chanpak-strong-extensions 567 18 585 12
~~~
