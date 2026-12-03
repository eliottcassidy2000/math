# Distant pairs determine the entire two-center repair

**PROVED.** Fix a simple triangle- and square-free graph $P$ on $d^2+1$ labelled sites, of maximum degree $d$, with the [two-center deficit profile](../two_centers_23_133_seven_rail_20261203/README.md). Two specified centers $u,v$ have positive deficits $a,b$; exactly $m=a+b$ other sites have deficit one, and the rest are saturated. At $d=3,7,57$, there are at most **two** labelled Moore completions. When two exist, interchanging the centers takes one to the other. The input determines whether an exceptional leaf edge is necessary and which pair it joins **before** any center assignments are tried. At degree 57, every completable input with fewer than 112 missing edges has a unique completion, and 112 is the sharp universal threshold for the first ambiguity. Statements about actual degree-57 completions are conditional on existence.

Write $C=P-\{u,v\}$ for the induced survivor graph. A *distant pair* consists of different survivors that are nonadjacent and have no common neighbor in $C$. These are just pairs at distance greater than two, including disconnected pairs. A *reporter* is a survivor $s$ of full degree $d$ in $C$; it reports all its distant partners. For an impossible input the following necessary tests may fail, in which case reject it.

## Discovering a missing edge among the survivors

As in the original inverse, degree sums force the number of new leaf-to-leaf edges to equal the indicator that $uv$ is newly added. With no such addition all survivor edges are known. A reporter has no center contact, so every other survivor is reachable from it in two steps inside $C$. An ordinary completion gives **no reports**.

Suppose instead the missing survivor edge is $xy$. The centers are adjacent in the completion. Their $q=d-1$ other neighbors on either side form two disjoint independent sets, with no edges between them. Each of the $q^2$ remaining grid cells has one neighbor in each set, with $d-2$ other cell neighbors. The two possibilities for $xy$ are a cell–cell edge and a side–cell edge.

Every reporter's two-step reach in the corrected survivor graph is complete. Erasing $xy$ changes it precisely when the reporter is adjacent to one endpoint. It then loses the other endpoint as a reachable site and reports that endpoint alone. The reported partner cannot have another surviving route because the full Moore graph has unique direct-or-two-step routes. For a cell–cell edge each endpoint has $d-3$ remaining grid neighbors, all reporters. For a side–cell edge the side has $d-2$ remaining grid neighbors, and the cell has all $d-2$ of its grid neighbors. Thus, at degrees 7 and 57, the two endpoints receive respectively **4 or 5**, and **54 or 55**, reports apiece. At degree 57 fifty-four reporters per endpoint identify a cell–cell edit; fifty-five identify a side–cell edit. A nonempty set of reports must name exactly two deficient leaves. Add their mutual edge and $uv$, rejecting if either was already present.

At degree three a side–cell edge still has one reporter per endpoint. A cell–cell edge can have no reporters. For a silent input, take those survivors $x$ of $C$-degree $d-1$ with exactly $d$ distant partners. In an ordinary completion a survivor of this degree touches one center, and its distant partners are the other survivors touching that center, numbering $d-2$ or $d-1$ according as the centers are adjacent or not. For the silent exceptional edge the two cells $x,y$ have $C$-degree $d-1$ and exactly $d$ distant partners: one another and each surviving neighbor of the other endpoint. Each of the other $C$-degree-$d-1$ sites has at most its $d-2$ original distant partners and one new partner (it cannot neighbor both cells). Thus the secondary test names exactly $x,y$. If it also returns nothing use the ordinary branch. At each step an incompatible pattern or the final verification below can reject the input. The extra silent test is harmless at all three degrees.

## Determining both complete neighborhoods

Call the corrected survivor graph $C'$ and put $f_s=d-\deg_{C'}(s)$. This integer is the number of its missing-center contacts. A valid completion has exactly $2q$ sites with $f_s=1$. Its sites with $f_s=2$ consist of the unique common neighbor for nonadjacent centers, or the empty set for adjacent centers. All other $f_s$ must be zero. On the $2q$ private sites, join pairs that are distant in $C'$. This graph must be **two disjoint cliques of size $q$**. Two sites on the same side lose their unique common neighbor at the center deletion, while a pair on opposite sides retains its direct or two-step route among the survivors. The partition is recovered by taking one private site together with its distant private partners.

Assign the two cliques to the named centers in the two possible orders. Join any $f_s=2$ site to both centers, restore the known or prescribed center edge, and retain an assignment exactly when it contains $P$ and its full adjacency $A$ satisfies $A^2+A=(d-1)I+J$. This tests the crossed squares as well as all other Moore conditions. All necessary steps followed from the completion, so the verification is sufficient. The earlier arbitrary-bipartite-component subset-sum collapses here because the target Moore order forces every surviving private pair on opposite sides to have a surviving short route. The algorithm uses neighborhood intersections and at most two final candidates.

Two assignments survive precisely when a completion exists and **all previously present center contacts outside $\{u,v\}$ are common to both centers**. Otherwise a private retained edge names its center. With adjacent centers, ambiguity requires all private spokes at both centers to have been erased. With nonadjacent centers the one shared neighbor can have lost at most one of its incident spokes. The smallest ambiguous deficit is therefore $2(d-1)$, achieved at any pair of centers by retaining all nonprivate incidences and erasing all private spokes. For degree 57 only $m=112,113,114$ can give two completions. At degree two the theorem fails: on a pentagon in cyclic order $0,1,2,3,4$, erase $01,12,34$ with centers $0,1$. Four labelled pentagons extend the remainder, spread over the ordinary branch and exceptional edges $24$ and $34$.

## The rank-two matrix over the reals and over two symbols

Let $B$ have as columns the two recovered zero-one neighborhood indicators on the survivors. Directly restricting the Moore equation gives
$$
 R=(d-1)I+J-C'-(C')^2=BB^{\mathsf T},
$$
where $C'$ now denotes the adjacency matrix. The two columns have private sites and hence have rank two over either field. Over the reals the nonzero eigenvalues of $R$ are those of $B^{\mathsf T}B$: $d-1,d-1$ for adjacent centers and $d-1,d+1$ for nonadjacent ones. Over $\mathbb F_2$ at odd $d$ the former two-by-two Gram matrix is zero, and the latter is the all-ones matrix of square zero. Thus $R^2=0$ for adjacent centers, while $\operatorname{rank}R^2=1$ and $R^3=0$ for nonadjacent centers. The resulting invertible linear map $I+R$ has exact order two or four, respectively. These are statements about the two-column incidence matrix and its field of coefficients. The neighbor supports, in addition to the rank, identify the physical edges.

## How 30,240 enters an exact completion count

In one fixed labelled completed graph, fix an unordered pair of centers. Count partial graphs for which both deficits are positive. With adjacent centers, ordinary deletions give $(2^q-1)^2$ choices of nonempty subsets of the two sets of private spokes. In the exceptional case the survivor edge is one of $2q^2$ side–cell edges or $q^2(q-1)/2$ cell–cell edges. The first choice leaves $2q-1$ spokes independently erasable and the second leaves $2q$ (the endpoints of the extra edge already have deficit one). The total for adjacent centers is
$$
 L_{\rm adj}=(2^q-1)^2+q^2(q+1)2^{2q-1}.
$$
Exactly $1+q^2(q-1)/2$ of these partials are ambiguous: erase all private spokes in the ordinary case, or all of them together with $uv$ and a cell–cell edge. For nonadjacent centers only the ordinary branch exists. Erase neither of the two common-neighbor spokes, or exactly one. The total is
$$
 L_{\rm non}=(2^q-1)^2+2\cdot2^q(2^q-1).
$$
Exactly three of these are ambiguous, since all private spokes must be removed. These formulas count incidences with a labelled completion. Counting distinct partial boards within its graph isomorphism class requires dividing the ambiguous incidences by two, because the center swap is a physical relabelling of that same completed graph.

**FINITE-EXACT.** Petersen has 30,240 labelled adjacency boards, 15 adjacent center pairs and 30 nonadjacent pairs per board. For a fixed adjacent pair there are 102 unique and three ambiguous patterns; for a fixed nonadjacent pair there are 30 unique and three ambiguous patterns. All 138 representative patterns were compared individually with all 30,240 labelled completions. Thus, counting the deficient graph and its **unordered named center pair**, there are exactly **73,483,200** uniquely completable partial boards and **2,041,200** doubly completable ones, or **75,524,400** distinct boards in all. This uses 30,240 as the number of labelled embeddings, independently of its divisor sum and decimal digit sum. [Petersen board census](../moore_diagonal_tiling_atlas_20261203/README.md)

The [independent decoder](completion_check.py) also checks 2,450 ordinary and 350 exceptional partials on the actual Hoffman–Singleton graph, across all 1,225 possible center pairs, and the degree-two failure above. Run `python3 -B completion_check.py` here.

## Recovering a Moore graph from cyclic triples after 102 erasures

**PROVED, conditional on the degree-57 graph.** Orient Moore edges backwards and all other pairs forwards in a known linear order. After any 102 or fewer vertex erasures, the surviving order and the labelled cyclic triples alone determine the whole undirected graph up to renaming erased sites. The [previous bounds](../moore_class_paths_and_odd_spectra_20261203/OVERLAP.md) are 99 erasures for this observation and 103 for a known induced adjacency matrix. The improvement uses the large number of hidden neighbors at sites with few classified edges.

The [cyclic-triple propagation theorem](../moore57_oriented_supergraphs_20261202/RECONSTRUCTION.md) leaves unresolved components of at most three sites. Mark the set $W$ of surviving sites with at most 31 known Moore neighbors. Each has at least 24 erased neighbors, since at most two incident pairs remain unresolved. Five such sites would have at least $5\cdot24-10=110$ erased neighbors between them, so $|W|\le4$. Every other site has at most 25 erased neighbors. For an unresolved nonedge outside $W$, at most $2\cdot25+4+1=55$ of its 56 internally disjoint three-edge paths touch an erasure, $W$, or a third site in the unresolved component. The [three-edge probe](../moore3307_paired_ears_20261203/CORE.md) recognizes a remaining path from the classified arcs and cyclic triples; a true edge has none. Thus the induced graph outside $W$ is known.

Temporarily erase $W$ too, giving at most 106 hidden sites. If their current number $m$ is at most 103, the induced-adjacency inverse applies directly. At $104\le m\le106$, at least $w=m-102$ of the hidden sites are marked and each still has at least $H=24-(106-m)$ hidden neighbors, since at most $106-m$ sites have been restored. We show how this forces one identifiable footprint. Iterate until the 103-site theorem applies.

Let $f_s$ be the number of hidden neighbors of a seen site $s$, observable from its degree. A seen site of deficiency one immediately gives a footprint. Otherwise the sites of deficiency two are edges of a simple graph on the hidden sites. Two of these edges intersect exactly when their seen sites are distant. A maximal clique of size at least four in this line graph is a star. If its size exceeds $F=\max f_s$, the whole footprint of its center is exactly the star together with the seen sites intersecting every member. This is the earlier line-graph inverse.

For a contradiction suppose that no such star exists. Set $b=114-m$. The [minimum-internal-degree argument](../moore_class_paths_and_odd_spectra_20261203/OVERLAP.md) gives a star of size at least $b\ge8$, so $F\ge b$. Choose a seen site attaining $F$, and denote its hidden neighbors by $T$. They are independent and their hidden neighbor sets are mutually disjoint. Let $Z$ be the union of these latter sets, and $Y$ the remaining hidden sites. Write $h_i$ for hidden degree. For every $r\in T$, the local pair identity from the same proof gives a star of size at least
$$
 F+b-2-h_r+\sum_{z\in N(r)\cap Z}(h_z-1).
$$
Indeed the seen site attaining $F$ consumes $F-2$ units in the pair identity while costing only one non-star contact. Since no star exceeds $F$, define
$$
 E=|Z|-F(b-2)\ \ge\ \sum_{z\in Z}(h_z-1)\ \ge0,
 \qquad |Y|=m-F(b-1)-E .
$$
In particular $h_r\ge b-2$ for all $r\in T$.

Of the $w$ marked sites guaranteed above, suppose $i$ lie in $T$ and $j=w-i$ outside. Then $E\ge i(H-b+2)$. The union of the hidden neighborhoods of the $j$ sites has size at least $jH-\binom{j}{2}$. Each of these sites has at most one neighbor in $T$, and at most one in each of the $F$ separate neighbor sets forming $Z$, by square-freeness. Every neighbor they see in $Z$ also has degree at least two there in the hidden graph, counting its incident edge to $T$. Thus the union inside $Z$ has size at most $\min(E,jF)$. Necessarily
$$
 jH-\binom j2\ \le\ m-F(b-1)-E+\min(E,jF)+j.
$$
There are no feasible integers. For $m=104,105,106$ the triples $(b,w,H)$ are $(10,2,22),(9,3,23),(8,4,24)$. The [finite inequality check](completion_check.py) tests $b\le F\le57$, $0\le i\le w$, and $i(H-b+2)\le E\le m-F(b-1)$. This completes the footprint argument.

Finally recover each marked survivor's name. Two known neighbors outside the initially hidden set identify at most one candidate by square-freeness. With at most one known neighbor there, every candidate has at least $57-3=54$ neighbors inside the initial hidden set. Two candidates would have at least $108-106=2$ common neighbors, which is impossible. All genuinely surviving names are therefore recovered. The proof gives a sufficient erasure bound.
