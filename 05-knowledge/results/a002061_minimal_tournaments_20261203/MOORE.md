# Iterating A002061 on the Moore branches

**PROVED for any diameter-two Moore graph of integral spectral gap, conditional at degree 57.** Put \(a(m)=m^2-m+1\). A graph of degree \(d=a(m)>2\) has spectral leg \(2m-1\). Deleting the root and its neighbors and adjoining one new point gives exactly \(a(d)\) sites. These are the parameters for a projective plane of order \(d-1\). There is a natural way to propose lines on these sites using the Moore neighbors. At degree 57 **at most 400 of the 3,136 required transverse lines can have this local form**. A family of 400 mutually compatible local lines exists at a fixed root exactly when a 400-vertex independent set avoids that root. Either condition is open for the hypothetical graph. [OEIS A002061](https://oeis.org/A002061) · [Moore spectral classification](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf)

| Index \(m\) | Odd leg | Degree \(d=a(m)\) | Candidate point count \(a(d)\) | Full transverse line count | Maximum local family at the displayed root |
|---:|---:|---:|---:|---:|---|
| 2 | 3 | 3 | 7 | 4 | 4, giving two Fano completions |
| 3 | 5 | 7 | 43 | 36 | 15, attained by 66,360 families |
| 8 | 15 | 57 | 3,193 | 3,136 | At most 400, with the equality criterion below |

At \(m=8\) the degree 57 is also the point count of a plane of order seven. In this note the second iteration asks for a plane of **order 56** on 3,193 sites. The separate order-seven geometry has an existing criterion by two 400-cocliques meeting in 343 vertices. The [leg-15 figurate selection](../odd_leg_fifteen_chanpak_20261203/FIGURATE.md) singles out this row by divisibility of its octahedral starting value. [Earlier order-seven criterion](../moore_30240_two_center_function_20261203/ROW-ERASURES.md)

## The line intersection formula

Fix a root \(o\). Its \(d\) neighbors are the heads. At each head \(i\) the other \(q=d-1=m(m-1)\) neighbors form a fiber \(F_i\). These fibers partition the induced peripheral graph \(B\). Distinct fibers are joined by perfect matchings, since each leaf needs \(q\) neighbors beyond its head and has at most one per other fiber. Two leaves in different fibers have, within \(B\), zero common neighbors if they are adjacent and exactly one otherwise. Leaves within the same fiber have zero common neighbors within \(B\).

Take points \(V(B)\cup\{\infty\}\) and declare the \(F_i\cup\{\infty\}\) to be the lines through infinity. A projective plane on these points with this pencil would need \(q^2\) more lines, each meeting each fiber once. For \(v,x\in F_i\), define the local candidate
\[
 L(v,x)=N_B(v)\cup\{x\}.
\]
For a collection of distinct such lines require that every two meet in exactly one point. This defines the partial families in the table. Every plane with the specified pencil must obey this pairwise test.

One center can contribute at most one line, as two different appends retain the same \(q\ge2\) neighbors. For \(q>2\), the line determines its center: two different neighborhoods of size \(q\) in the same \((q+1)\)-set would share at least \(q-1>1\) points. For \(q=2\) choose one center per line. Distinct centers in the same fiber have disjoint neighborhoods, so whenever two or more of them supply lines they all append the same point \(x_i\) of that fiber.

For distinct fibers and local rows from \(v\in F_i,w\in F_j\) (with appends \(x\in F_i,y\in F_j\)), the intersection size is
\[
 |L(v,x)\cap L(w,y)|=1-[v\sim w]+[x\sim w]+[v\sim y].
\]
The first two terms count common neighbors outside the two fibers. The last two count the possible intersections within the two fibers. If each fiber contributes at least two lines, none of its selected centers can beat the cross-fiber matching by being adjacent to the common append in the other fiber: otherwise the formula forces adjacency to each of at least two distinct centers there. With those terms zero the formula forces \(v\not\sim w\) throughout.

## Extracting an independent set and classifying equality

Collect all centers from fibers supplying at least two rows. From each fiber supplying just one row, take its head instead of its center. These vertices form an independent set \(C\) in the **full** graph: different heads are nonadjacent, a head only sees its own fiber, and centers from different multiple-row fibers are nonadjacent by the formula. The size of \(C\) equals the number of local rows.

The minimum eigenvalue of the full graph is \(-m\), since its nonprincipal eigenvalues solve \(z^2+z=q\). For an independent set of size \(c\) in \(n=d^2+1\) vertices, subtract \((c/n)\mathbf1\) from its indicator and apply the minimum eigenvalue bound. This gives \(c\le nm/(d+m)=m((m-1)^2+1)\). Equality puts the centered vector in the \(-m\) eigenspace and gives exactly \(m\) neighbors in \(C\) for every vertex outside \(C\). In particular the extracted set is disjoint from the root, giving the forward implication of the stated criterion.

Conversely let \(m\ge3\) and suppose such an equality set \(C\) avoids \(o\). Precisely \(m\) heads belong to \(C\). Each of the other \(d-m=(m-1)^2\) heads has exactly \(m\) children in \(C\), forming a set \(S_i\). Choose any mark \(x_i\in S_i\) in each of those fibers and take all \(L(v,x_i)\) for \(v\in S_i\). Different rows within one fiber intersect at their common mark. Across two such fibers the intersection formula gives one, since all four named vertices are in \(C\).

In each of the \(m\) remaining fibers choose a single center \(w_i\) to provide the row \(L(w_i,w_i)\). For pairwise intersections to be one it suffices that the \(w_i\) are pairwise nonadjacent and avoid the neighbors of all the chosen marks. Removing all these neighbors leaves at least \(q-(d-m)=m-1\) choices in each fiber.

Here is the independent-transversal step. For \(m\ge3\) sets of size at least \(m-1\), where cross-set edges form matchings in a triangle-free graph, one can choose a pairwise nonadjacent representative from each set. If one set has at least \(m\) sites, reserve it last and choose greedily. Otherwise all sizes equal \(m-1\). If a matching is imperfect, choose an unmatched site at one end first and reserve the opposite set last. If every matching is perfect, pick two sites in different sets with the same neighbor in the last set. The two are nonadjacent by triangle exclusion. Choose the remaining sites greedily as the last set has lost at most \(m-2\) choices. This is the complete-base case of the independent-transversal formulation of correspondence coloring. [Bernshteyn, Kostochka and Pron](https://arxiv.org/abs/1609.00763)

The choices complete a maximum family, for **every** choice of the multiple-row marks. At degree 57 each 400-coclique avoiding the root therefore admits at least \(8^{49}\) different maximum families.

For \(m\ge3\) these parameters also recover every maximum family uniquely. In the extracted maximum set, any unused fiber could supply an additional head, so all fibers are used. The \(m\) head fibers are exactly the singleton fibers. In any multiple-row fiber, an append outside \(C\) would have all \(m\) of its neighbors in \(C\) among the centers in other multiple-row fibers, violating the intersection formula. Thus its append indeed belongs to \(S_i\). In a singleton fiber its center has its head and \(m-1\) multiple-row centers as neighbors in \(C\). It cannot be adjacent to the mark of another fiber with at least two centers. Its adjacency to even one such center then forces its own appended site to be itself, by the same formula and the matching property. The two singleton centers must be nonadjacent, because two adjacent self-appended rows would meet twice. These are exactly the choices in the construction.

## Sharp finite comparisons

**FINITE-EXACT.** At one labeled Petersen root there are eight candidate local lines, and exactly two four-line compatible families. Either four-line family, together with the three pencil lines, gives the actual Fano plane on the seven sites. At a fixed labeled Hoffman–Singleton root, exhaustive independent-set branching gives 70 independent 15-sets avoiding the root. For each, 108 triples of singleton centers admit completion, giving 948 choices after the marks are included. All \(3^4\) choices of the multiple-row marks occur. The unique reconstruction above makes the total **66,360** distinct labeled maximum families. The finite controls verify intersections of explicit physical lines. The order-57 conclusion quantifies over every valid Moore graph and every choice of root. It supplies a lower bound of 2,736 nonlocal lines for any plane overlay with its pencil, while existence of the Moore graph, the order-56 plane, and such a joint overlay remain undecided by the argument.

Run `python3 -B 05-knowledge/results/a002061_minimal_tournaments_20261203/moore_lines.py` from the repository root. [Exact checker](moore_lines.py)

## The two Petersen planes give a least-order tournament family

**PROVED with finite-exact counts.** Label the three two-site fibers \(A,B,C\), with their sites addressed by bits. The eight possible transverse triples are bit triples; the two Fano completions take the four even triples or the four odd triples. Each completion orients its seven lines cyclically, giving seven independent bits. Every pair lies on exactly one line, so this recipe gives a tournament and reversing one bit flips exactly the three arcs of its line. The [single-plane classification](../source_sink_fano_seven_divisors_20261201/README.md) gives counts 171 and 189, with 189 on the sixteen Paley states. Both require seven vertices: for six vertices each directed Hamiltonian path is determined by its ordered three pairs of consecutive vertices, since each pair has a unique valid internal order. Hence at most \(6!/2^3=90\) paths are possible on six vertices, and fewer vertices can be padded to six by sources.

Here the two Fano planes share their three lines through infinity. Their cubes give **240** different labeled tournaments in all, 208 of height 171 and 32 of height 189. The intersection consists of exactly 16 states, all of height 171. Indeed belonging to both cubes forces all eight choices of a transversal triple to be cyclic. Fixing two fiber sites shows that every comparison between two fibers has a common orientation, giving either direction around \(A,B,C\). The three pencil bits remain free.

There is an arc-by-arc edit formula across the two cubes. In either cube use \(s\in\{0,1\}^3\) for the pencil bits. Use \(u\in\{0,1\}^4\) for the transverse lines, with zero in the direction \(A\to B\to C\to A\). Match each even transverse triple \(i\) with its bitwise complement as index \(i\) on the odd side. Distinct-index transversal lines share exactly one pair of sites; matching-index lines share none. Thus the number of physical arcs differing between states in the two planes is
\[
 3\,d_{\rm Ham}(s,s')+\sum_{i\ne j}[u_i\ne u'_j].
\]
The unique closest state of the opposite cube keeps \(s\) and takes \(u'_j\) to be the majority of the three \(u_i\) with \(i\ne j\). Its distance is 0, 3 or 4 according as the weight of \(u\) is in \(\{0,4\},\{1,3\},\{2\}\). Every height-189 state has nearest opposite-cube endpoint at height 171, three physical arcs away. If height 189 must also hold at that endpoint, the minimum is six, with exactly two choices for each starting state. These distances keep the seven point labels and the two planes fixed. Allowing arbitrary permutations identifies all the Paley tournaments. The [verifier](moore_lines.py) also computes path counts directly in these cubes and checks the distance and nearest-state statements.

The two planes also give an explicit recursive switch. At each common board of height 171, each plane has exactly one three-arc line reversal raising the count to 189. The two triangles are disjoint as vertex sets. Reversing both gives a fourth tournament of height 171 lying outside both orientation cubes. For example, in outgoing-bitmask notation on labels 0 through 6 take
\[
 (14,76,56,112,35,67,21).
\]
Reverse either directed triangle on \(\{0,2,4\}\) and \(\{1,3,5\}\), with the other arcs fixed. If the two Boolean choices are \(x,y\), the four counts are exactly
\[
 H=171+18(x\mathbin{\mathrm{XOR}}y).
\]
The endpoints read \(171=3\cdot57\) and \(189=9\cdot21\). Dividing both by nine gives 19 and 21, while the actual seven-site counts retain the common factor. All four tournaments have least possible order for their respective heights. In an ordered join of \(k\) copies, the counts multiply, so exactly \(2^k\binom{k}{j}\) of the \(4^k\) choices yield \(171^{k-j}189^j\). This is a marked recursive family on \(7k\) vertices. The least orders at those product heights require their own comparison.
