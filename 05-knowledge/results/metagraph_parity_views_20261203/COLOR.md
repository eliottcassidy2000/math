# How much shared information recovers the line arrangement?

**PROVED.** For every tournament order \(n\ge5\), a binary linear summary of the blue line address must retain its full dimension to recover the wiring from the separate endpoint reports defined below. Arbitrary shared tags have a different exact optimum, the maximum matching size of a bipartite graph. At order five the ordinary open and closed degree margins of the two colors permit **32,795,280** directed colored arrangements on the named converse-merged nodes. A score profile observable computable on either endpoint reduces that number to four.

## Which data each endpoint reports

Take the Hamiltonian spine \(0\to1\to\cdots\to n-1\). A tiling records one backward-arc bit on each of the \(m=\binom{n-1}2\) nonspine pairs. Complement flips all these bits, pairing one open tiling (corner \(0\to n-1\)) with one closed tiling (corner \(n-1\to0\)). Reflection \(R\) sends pair \((i,j)\) to \((n-1-j,n-1-i)\). Here a **blue line** has both tilings reflection-fixed. Every other line and its reflection give two distinct black lines with the same merged endpoints. Work with one per reflected black pair, so final literal black multiplicities are doubled. Distinguish the open and closed copies of every node even when their class names agree.

Use the existing odd class-fibre and mirror allocation theorems. A self-converse ordinary class has odd blue and even literal-black tiling counts. For a non-self-converse class these are zero and odd. After merging converse names their common node has zero blue and twice an odd literal-black count. Suppressing parallel lines or counting a loop only once as an incidence changes the observation. The five-site pure-blue regular tournament already has three distinct neighbors. [THM-643, blue/black line parity](../../../01-canon/theorems/THM-643-blue-black-line-parity-structure.md) · [THM-4731, paired black lines](../../../01-canon/theorems/THM-4731-tiling-line-metagraph-self-lines-by-twisted-burnside-sigma-twins-depth-and-the-tribonacci-partner.md) · [Earlier slot characterization](../metagraph_slot_parity_matching_factor_20261202/README.md)

Give each line unit a tag that is the same at its two ends. A unit means one blue line or one reflected black pair. Each named node reports, separately by color and by tag, its open and closed incidence counts. Each histogram is available, but which open occurrence was matched to which closed occurrence has been erased. In this inference model any pairing of matching color and tag is allowed. A reported wiring is the matrix of directed class-to-class multiplicities, with actual parallel copies aggregated. The test asks whether the supplied histograms force that matrix. Abstract alternatives need not arise from the genuine tournament fibration. The known [agreement-path formula](../session151_spectrum_metagraph_20261103/incidence/INCIDENCE.md) computes the actual matrix if representatives and full isomorphism information are supplied.

### Minimum number of shared tags

Fix one color. Its bipartite support has one open copy and one closed copy of each incident node, with edges the supported class pairs. A tag suffices on a batch of units exactly when their support lies in a single star. Indeed the two margin lists determine the contribution of such a batch. If there are at least two distinct open and two distinct closed labels, two units have different labels at both ends. Crossing their mates changes the class matrix while preserving all reported histograms. Even after forgetting direction the change remains visible. As a formal quadratic polynomial its difference is \((X_i-X_k)(X_j-X_l)\) for distinct tails \(i,k\) and distinct heads \(j,l\).

The minimum number of arbitrary tags is precisely the bipartite vertex cover number, equivalently the maximum matching size \(\nu\) by König's theorem. Every usable tag is a star and contributes a possible cover vertex. Conversely, assign each line unit to a cover vertex incident with it and use that vertex as its tag. The argument allows loops in the original metagraph because the two copies of the incident class are separate here. If color is independently reported, the two color layers may reuse tag symbols and their joint optimum is the larger of their two minima. This is a support-dependent optimum. Its tag design can use the actual wiring, and its cost counts the fixed-width tag alphabet rather than the cost of supplying the design.

## Every shared linear blue address bit is necessary

Let \(b=(m+\lfloor(n-1)/2\rfloor)/2=\lfloor(n-1)^2/4\rfloor\). A blue line is uniquely addressed by its open member. Omit the fixed zero corner bit and take one bit on every remaining reflection orbit. This gives \(V=\mathbb F_2^{b-1}\). The closed member locally recovers the same address by complementing its mask. Write \(O(x),C(x)\) for its open and closed class labels. Since both are self-converse, the ordinary and merged conventions coincide here.

**Theorem.** If a common binary affine-linear tag on \(V\) makes the separate endpoint histograms determine the full blue matrix, its linear part has rank \(b-1\) for \(n\ge5\). At \(n=3,4\) rank zero suffices.

By the star criterion, every vector \(s\) in its kernel must satisfy
\[
 O(x)=O(x+s)\quad\hbox{or}\quad C(x)=C(x+s)\qquad(x\in V).
\]
At \(x=0\) the open end is transitive. Only the zero mask gives that class because a transitive tournament has a unique Hamiltonian path. Its closed end is \(T_n^*\), all nonspine arcs backwards. Its unique Hamiltonian cycle is the increasing order, closed at 0. Starting the cycle at 0 forces 1, then 2, and so on until all vertices have been visited, since a premature return would close a shorter cycle. Thus the closed paths of this class are the \(n\) rotations of the one cycle. For \(n\ge4\) its automorphism group is trivial. Its only equal-score pairs are the two bottom scores and the two top scores, and an automorphism cannot interchange either pair. Its unique anti-automorphism is consequently \(i\mapsto n-1-i\). In the rotation beginning at \(k\), path reversal is the permutation \(i\mapsto 2k-1-i\bmod n\). So the blue closed paths occur exactly at \(2k=0\bmod n\). This uses the [transitive partner and its marked path structure](../../../01-canon/theorems/THM-4731-tiling-line-metagraph-self-lines-by-twisted-burnside-sigma-twins-depth-and-the-tribonacci-partner.md).

At odd \(n\) this eliminates every nonzero \(s\) using only the transitive node. At even \(n=2h\), the only other candidate is the half-rotation. Its open address \(s\) toggles all pairs crossing the two consecutive halves except \((0,n-1)\) and \((h-1,h)\). Indeed the circular rotation reverses the comparison order between halves; the preserved old and new joins supply the two exceptions.

For even \(n\ge6\) take \(x\) with precisely \((0,n-2),(1,n-1)\) toggled. Let \(g(T)=\sum_i\binom{d_i^+}2\) count transitive triples and \(B=\binom n3\). The four blue addresses give the following exact counts.

| Address | Open \(g\) | Closed \(g\) |
|---|---:|---:|
| \(0\) | \(B\) | \(B-(n-2)\) |
| \(s\) | \(B-(n-2)\) | \(B-(n-2)\) |
| \(x\) | \(B-2(n-3)\) | \(B-(n-2)-2(n-4)\) |
| \(s+x\) | \(B-(n-2)\) | \(B-(n-2)-2\) |

For the calculation start with outdegrees \(n-1-i\) at 0. At \(s\) subtract \(h\) in the first half and add \(h\) in the second, undoing the two exceptional toggles at their endpoints. Toggling a forward edge \(a\to b\) changes \(g\) by \(1+d_b-d_a\); the two edges of \(x\) have disjoint endpoints. Closed degrees equal \(n-1-d_i+[i=0]-[i=n-1]\) at the corresponding open word. These substitutions give the table. The two changes from \(x\) to \(x+s\) are \(n-4\) and \(2n-10\), both positive. This eliminates the last kernel candidate. At order four the two blue lines have the same closed class, hence already form a star; order three has one line. Keeping the entire address pairs each blue line with itself as a marked unit and gives the matching upper bound.

**Consequence for a reflection-invariant global tag.** Suppose a single affine-linear binary map is defined on *all* open addresses and takes the same value on \(x,Rx\). Every output coordinate gives equal coefficients to two tiles that reflection exchanges. Their contributions cancel over \(\mathbb F_2\) on every blue input. A distinct reflected pair of noncorner tiles exists at every \(n\ge5\). Simultaneously changing both kills no blue admissibility condition, yet this nonzero blue address change lies in the kernel. Therefore no such tag, of any output width, suffices for blue wiring in this observer model. This obstruction concerns identical output labels under reflection; allowing the outputs themselves to transform or using nonlinear tags changes the question.

## How much smaller nonlinear tags can be

For \(n=2h+\epsilon\), \(\epsilon\in\{0,1\}\), each self-converse tournament has a reversing involution with \(h\) pairs and \(\epsilon\) fixed sites, as furnished by a blue path. Label the pairs and normalize their two positions by the direction of the arc within each. Between two pairs there are two independent orientation bits, since the other two edges are forced by the involution. If there is a fixed site, one further bit per pair suffices. Thus there are \(2^{h(h-1)+\epsilon h}=2^b\) labeled-pair descriptions before dividing by the action of \(S_h\) on the pairs. The quotient maps onto the self-converse classes. [Prior involution-based class enumeration](../tournament_weak_cut_symmetry_20261129/README.md)

A permutation moving \(l\) pairs moves at least \(l(h-l/2-1)\) unordered pair positions, because at most \(\binom{h-l}{2}+l/2\) positions are setwise fixed. For every nontrivial orbit of those positions, four choices at one position determine all the others or are inconsistent. The resulting fixed fraction is at most \(2^{-l(h-l/2-1)}\). Extra bits at a fixed site can only decrease that fraction. Summing over at most \(h^l\) permutations of support \(l\), the total nonidentity fixed fraction is bounded by \(\sum_{l=2}^h(h2^{1-h/2})^l=o(1)\). Burnside gives at most \((1+o(1))2^b/h!\) self-converse classes. Consequently a nonlinear support-designed blue tag saves **at least \(\log_2(h!)-O(1)\) fixed-width bits per incidence** compared with every linear blue address tag. The bound is asymptotic; at small orders rounding can remove the saving.

## Exact inverse counts

For color-separated untagged margins \(r,c\), possible directed matrices are precisely the nonnegative integer contingency tables with these margins. Each is realizable at the level of matching open and closed slots. Each black unit can then be doubled into a reflected pair. If each end also reports the ordered pair of merged score profiles of the open and closed node, the counts factor over these profile-pair blocks. The other end's profile is computable from the degree formula above; the class name at the far end remains unknown. A merged score profile is the lexicographically lesser sorted degree list of the tournament and its converse. Rewiring inside a block cannot change the reported profiles.

| Order | Merged nodes | Minimum arbitrary blue tags | Minimum arbitrary black tags | Linear blue bits | Blue / black wirings with score-profile margins |
|---:|---:|---:|---:|---:|---|
| 3 | 2 | 1 | 0 | 0 | 1 / 1 |
| 4 | 3 | 1 | 1 | 0 | 1 / 1 |
| 5 | 10 | 6 | 5 | 3 | 1 / 4 |
| 6 | 34 | 9 | 22 | 5 | 600 / 5,868,086,701,579,583,203,457,064,868,663,394,754,895,872,000,000 |
| 7 | 272 | 72 | 216 | 8 | not enumerated |
| 8 | 3,528 | 162 | 3,085 | 11 | not enumerated |

At seven, 79 nodes occur as open blue endpoints and 79 as closed blue endpoints. Blue arrows cross cyclic-triangle parity. The two parity parts have equal margins in support size, respectively 40 open versus 40 closed and 39 versus 39. Yet both parts have maximum matching exactly 36. Thus even the balanced support sizes within each parity fail to permit a bijection from open nodes to closed nodes along genuine blue lines. The missing seven come from actual neighbor sets. [Inherited odd-order parity law](../metagraph_directed_triads_20261129/README.md)

At five the two independent ambiguous score blocks in the black layer each admit two tables. At canonical tiling representatives in the replay's bit order, one block has actual cells \((6,6),(6,13),(13,13)\), all of multiplicity one; the other has \((5,12),(4,13)\), both of multiplicity one. Testing one designated binary entry per block recovers the native black matrix, for instance the presence of \((13,6)\) (absent) and \((4,13)\) (present). Two binary answers are optimal uniformly over the four alternatives. At the same order discarding the score-profile tags leaves 2,892 blue tables and 11,340 black tables. The node counts and numbers of each color of line are unchanged throughout these alternatives.

There are two natural sampling laws even for this finite comparison. Drawing uniformly from the 32,795,280 different matrices gives the native one probability \(1/32{,}795{,}280\). Pairing the *individual* open and closed slots uniformly makes multiplicities matter. For one color, a prescribed matrix \(a\) has probability
\[
   \frac{\prod_i r_i!\prod_j c_j!}{L!\prod_{ij}a_{ij}!},\qquad L=\sum r_i.
\]
Partition each row's labeled slots among the receiving columns, then permute arrivals among that column's slots. The actual five-site blue matrix has probability \(1/2520\) and the folded-black matrix \(4/10395\). Pairing these colors independently gives the actual directed metagraph probability **\(1/6{,}548{,}850\)**. The genuine complement is deterministic; these fractions quantify the stated alternatives.

**FINITE-EXACT.** The [replay](color_check.py) imports the existing [actual Hamiltonian-frame and colored arrow census](../metagraph_directed_triads_20261129/small_census.py). It uses integer row-filling with memoized residual margins for the table counts; column identities are retained even when their residuals coincide. The bipartite matching at each size is certified by constructing a vertex cover of equal cardinality and checking all support edges. Run `python3 -B color_check.py --max-order 8` here for the full table. The script also checks the triangle-count witness at all even orders through 40.
