# The torsion triple, ten small tilings, and the square-sum distance of a perfect midpoint

At five sites the mixed classes with 13, 9 and 9 Hamiltonian paths form a transitive triangle. There is a unique way to label these classes by the three remaining small torsion groups that preserves both the PPVW number and subgroup comparability. The ten other large-order torsion types support a different exact correspondence, with the open, closed and reflected tilings on three and four sites. These are finite comparisons with stated predicates. The square-sum construction below actually moves an odd bracket to a new midpoint while preserving its width. The case 27–9–7–29 shows which step still needs a tournament construction.

## The arithmetic input

Write \(C_j=\mathbb Z/j\mathbb Z\) and \(D_j=C_2\times C_j\). For a group \(T\) with elliptic-curve counting exponent \(1/d_T\), the historical PPVW model predicts the family rank limsup is at most \(C(T)=1+\lfloor24/d_T\rfloor\). Dujella's table reports lower bounds \(R(T)\) on the individual-curve supremum. The figures below use the table checked on November 29, 2026. [PPVW, §8.3](https://jvoight.github.io/articles/bounded-ranks.pdf) · [Dujella's record curves](https://dujella.github.io/tors/tors.html) · [Earlier repository comparison and its nine doubled rows](../moore_mazur_contacts_20261129/TORSION.md)

| Torsion groups, in the displayed order | PPVW number | Listed individual rank lower bounds |
|---|---:|---|
| \(1,C_4\) | 21, 7 respectively | 32, 13 |
| \(C_2,C_3,D_2\) | 13, 9, 9 respectively | 22, 15, 15 |
| \(C_5,C_6,D_4\) | 5 | 10, 10, 10 |
| \(C_7,C_8,D_6\) | 3 | 6, 6, 6 |
| \(C_9,C_{10},C_{12},D_8\) | **2** | 4, 4, 4, **3** |

The last four rows of types have exponents \(1/18,1/18,1/24,1/24\). PPVW lists 1 for each in its adjacent column of then-known *lower* bounds on the limsup. This explains the frequent off-by-one reading. The numerical coincidence at the first pair concerns the two missing integers, 21 and 7, in the Hamiltonian-path question. The ranks and tournament counts have different quantifiers. [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

## A unique three-class assignment

**FINITE-EXACT.** On distinct members of \(\{C_2,C_3,D_2\}\), color a comparison blue if one group embeds in the other, black otherwise. Retain the historical PPVW numbers as vertex weights. The only comparable pair is \(C_2,D_2\). The following bijection preserves weights and precisely these two colors in the five-site metagraph. A black line counts once after pairing reflected copies. [Five-site atlas](../merged_metagraph_black_quotient_bridges_20261020/census_n5.json)

| Group | Owner in October atlas | Tiling mass = ordinary Hamiltonian count | Blue tilings | Paired-black degree |
|---|---:|---:|---:|---:|
| \(C_3\) | 1 | 9 | 1 | 4 |
| \(D_2\) | 5 | 9 | 3 | 3 |
| \(C_2\) | 6 | 13 | 3 | 5 |

The owner of mass 13 must receive \(C_2\). Among the two nines, exactly one has a blue line to 13. This forces the whole assignment. There is one line on each side. Orienting the lines from the open frame to its closed complement gives \(C_3\to D_2\to C_2\) and \(C_3\to C_2\). Equivalently the arrows increase the lexicographic pair \((C(T),\dim_{\mathbb F_2}T[2])\). The 13-owner also has one paired-black loop.

This supplies a hostile test for extending the same rule to all five small torsion types. A blue edge would be required from the 13-owner labeled \(C_2\) to the owner labeled \(C_4\). Neither of the other two mixed owners, of masses 5 and 11, has a blue edge to 13. The three-class correspondence is maximal among extensions inside the five mixed owners constrained to include \(C_4\). The two nines have the same score sequence \(1,1,2,3,3\). Their blue neighborhoods distinguish them. [Odd blue sheets and the 29 edge](../metagraph_interacting_blocks_20261129/README.md)

## The two nines actually occur at different ports of the 29-edge

**FINITE-EXACT.** Let \(9_a\) denote the mass-nine owner with one blue tiling, \(9_b\) the one with three. For vertex deletion, the six-site shared edge and its two completions have the following multisets of five-site Hamiltonian counts, with the nines resolved by owner. Here a numeral followed by a superscript in parentheses indicates multiplicity, and the 5-cards in the 29 rows are a converse pair. The 17 and 5 rows have the other two vertices of the cyclic and transitive triangles, respectively. [Shared-edge atlas](../metagraph_interacting_blocks_20261129/TRIADS.md)

| October six-site mask | Height | Deletion cards |
|---|---:|---|
| 1 | 17 | \(1^{(2)},9_a^{(4)}\) |
| 32 | 5 | \(1^{(2)},3^{(2)},5^{(2)}\) |
| 43 | 29 | \(5^{(2)},9_b^{(2)},13^{(2)}\) |
| 50 | 29 | \(5^{(2)},9_b^{(2)},11^{(2)}\) |
| 58 | 29 | \(3,9_a,9_b^{(2)},11,13\) |

The physical reversal from 50 to 58 changes only the arc between sites 3 and 5. In the order of deleted sites \(0,1,2,3,4,5\), its actual one-card changes are
\[
 11\to13,\quad 5\to9_b,\quad 9_b\to9_a,\quad
 9_b\to9_b,\quad 5\to3,\quad 11\to11.
\]
Deleting an endpoint removes the marked arc, as in entries four and six. Deleting site 2 preserves that arc and changes which of the two equal-height nines occurs. Thus the residual torsion labels do carry a concrete port coordinate at this six-site seed. Both smaller tournaments on this port have nine paths but different extension behavior. Deleting site 0 reactivates the same neutral arc as an exact \(11\to13\) flip.

**PROVED with finite seed.** The induced-subtournament path polynomial \(F_T(z)=\sum_{S\subseteq V}H(T[S])z^{|S|}\) separates the two 29s first at its one-deletion coefficient:
\[
 F_{43}-F_{50}=F_{58}-F_{50}=4z^5 .
\]
The ascending coefficients at mask 50 are \((1,6,15,32,51,50,29)\). One can also read the identity directly from the bivariate packing exchanges. A packing supported on \(s\) vertices contributes its ordinary weight to all supersets, giving \(F_T(z)=z^nG_T(2,1+1/z)\). Substituting in the [six-site packing exchange](../metagraph_interacting_blocks_20261129/TRIADS.md) proves the formula. For any ordered-join context \(L\to T\to R\), induced subtournaments split over the same factors, whence the new defect is exactly \(4z^5 F_L(z)F_R(z)\). Alternatively, retaining every vertex of the original seed independently with probability \(t\) gives expected difference \(4t^5(1-t)\). Size six is the first order where equally scored tournaments of equal height can have distinct \(F\). Through order five every proper subset has size at most four and its path count is \(1+2c_3\). The total triangle count is fixed by scores, and each triangle belongs to the same number of subsets of a prescribed size.

## Ten large-order torsion types as ten framed tilings

**FINITE-EXACT.** Use the two tilings on three sites and the eight on four sites, the first two orders having a free arc. Literal path complement and positional reflection are commuting involutions. There are three open blue flags, three closed blue flags and four black flags. For a literal blue line \(e\) between tournaments \(U,V\), count a loop's two endpoints separately.

| Blue line | \(c_3(U)+c_3(V)\) | \(H(U)+H(V)\) |
|---|---:|---:|
| Transitive triple to cyclic triple | 1 | \(1+3=4\) |
| Transitive quadruple to strong quadruple | 2 | \(1+5=6\) |
| Loop on the strong quadruple | 4 | \(5+5=10\) |

Here \(H=1+2c_3\) at both sizes since only a directed triangle can enter an odd-cycle packing. Each of the two PPVW triples of thresholds five and three contains exactly one group for each \(r=\dim_{\mathbb F_2}T[2]=0,1,2\). Assign that group to the blue line on which \(c_3(U)+c_3(V)=|T[2]|=2^r\). Choose the open end for threshold five and the closed end for three. Complement now pairs \(C_5\leftrightarrow C_7\), \(C_6\leftrightarrow C_8\), \(D_4\leftrightarrow D_6\). This orientation convention can be reversed on all three lines.

The four remaining groups have coordinates \(\delta=[d_T=24]\) and \(\epsilon=r-\delta\). Listed in bit order \(00,01,10,11\), they are \(C_9,C_{10},C_{12},D_8\). Assign \(\delta\) to closedness of a black flag. At the open end of its literal line the tournament has one singleton strong component and one directed triangle. Assign \(\epsilon=0\) when the singleton dominates and \(1\) when it is dominated. The resulting masks in the October convention are

| \((n,t)\) | (3,0) | (3,1) | (4,0) | (4,1) | (4,2) | (4,3) | (4,4) | (4,5) | (4,6) | (4,7) |
|---|---|---|---|---|---|---|---|---|---|---|
| Group | \(C_5\) | \(C_7\) | \(C_6\) | \(D_6\) | \(C_9\) | \(D_8\) | \(C_{10}\) | \(C_{12}\) | \(D_4\) | \(C_8\) |

On these four flags reflection switches \(\epsilon\) and complement switches \(\delta\). On the other six flags reflection fixes each and complement exchanges the two stated thresholds. Thus the assignment respects two explicitly specified commuting involutions. The total path-count sums 4, 6, 10 also reproduce the three recurring record values. The action on torsion *labels* is defined by the finite coordinates. Individual elliptic curves, free generators, and group homomorphisms between the paired types are outside its data. In particular \(D_8\)'s record 3 breaks the putative universal doubling.

## A square-sum geodesic at every odd Mersenne exponent

**PROVED.** In the square-sum graph \(S_N\), vertices are \(1,\ldots,N\), and two distinct integers are adjacent when their sum is a square. For every odd \(p\ge3\), set
\[
 a=2^{(p-1)/2},\qquad E=2^{p-1}(2^p-1)=a^2(2a^2-1),\qquad M=2a^2(a-1)^2 .
\]
Primality of \(2^p-1\) is unnecessary. For every odd \(u\) with \(0<u<M\), the graph distance between \(E-u\) and \(E+u\) in \(S_{E+u}\) is exactly three. A shortest path is
\[
 E-u,\quad M+u,\quad M-u,\quad E+u .
\]

Indeed \(E+M=(2a^2-a)^2\), and \(2M=(2a^2-2a)^2\). The four numbers are distinct because \(E-M=a^2(4a-3)>0\) is divisible by four, whereas \(2u=2\bmod4\). All lie inside the stated vertex interval. A direct edge would require \(2E=2^p(2^p-1)\) to be square despite its odd 2-adic valuation. A two-edge walk would give two squares differing by \(2u=2\bmod4\), which squares cannot do. This is the same two-reflection operation used by the [primitive Pythagorean square-sum chain](../chanpak_berggren_square_bridge_20261117/squares/PROOF.md), here with explicit colors and a distance certificate.

For \(p=61\) the inner midpoint is exactly **2658455986618071590971936030177886208**. The reflection in the square \(E+M\) subtracts **4951760153682756585775955968** from the midpoint and reverses the two ends of each bracket. For \(u=1\), the two odd integers in each bracket index adjacent primitive Pythagorean triples on the consecutive-parameter Berggren spine. The indexing is \(P(h)=(h,(h^2-1)/2,(h^2+1)/2)\) for odd \(h\ge3\). The edge \(h\to h+2\) is the Euclid-parameter move \((m,n)\mapsto(2m-n,m)\) at \((m,n)=((h+1)/2,(h-1)/2)\). A reflection in an even square conjugates the advance by two to a retreat by two wherever the indices stay positive. [Primitive-spine transfer, §2](../chanpak_collatz_pythagorean_mills_20261128/README.md)

The first case is decisive about scope. At \(p=3,u=1\) the geodesic is \(27,9,7,29\). Actual tournaments attain a physical \(27\to29\) arc reversal, while 7 is forbidden. Thus square-sum reflection preserves the bracket width exactly but cannot send every attainable pair of Hamiltonian counts to another attainable pair. A tournament-side use at exponent 61 needs a marked construction realizing that reflection on a chosen pair. [Actual 27-to-29 marked arc fibres](../chanpak_arc_fiber_grammar_20261122/SELF-CONVERSE.md)

Run `python3 -B arithmetic.py` in this directory. It reads the complete three-, four-, and five-site ledgers, reconstructs the assignments and directed sides, and instantiates the geodesics for the listed exponents.
