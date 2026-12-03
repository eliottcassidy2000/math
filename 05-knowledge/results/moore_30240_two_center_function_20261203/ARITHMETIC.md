# Two actions on 30,240 objects and a matching-cut spectrum

**PROVED** for the incidence correspondence and the general inequalities below. The Hoffman–Singleton spectrum uses two **FINITE-EXACT** inputs, explicit witnesses and a finite coordinate normalization. The degree-57 specialization is **CONDITIONAL** on existence.

## Which occurrences share a mechanism?

Write $N=30{,}240=2^5 3^3 5\cdot7$. The divisor sum is $63\cdot40\cdot6\cdot8=120{,}960=4N$. Its decimal digit sum is 9 and $N/9=3360$. Multiplicative perfection and the decimal Harshad property follow by these independent computations. [Earlier divisor-sum ledger](../analogy_reduction_atlas_20261025/LEDGER_15_25_MULTIPERFECT.md)

* The distinct labelled Petersen adjacency matrices on ten fixed sites number $10!/120=N$. The Petersen torsion chart, paired-tiling atlas, metric pentagon audit, and tournament reciprocity comparison all use that same orbit. [Torsion chart](../moore_mazur_contacts_20261129/PETERSEN.md), [tiling atlas](../moore_diagonal_tiling_atlas_20261203/README.md), [metric pentagons](../erdos23_session_synthesis_20261130/PENTAGON.md), [reciprocity comparison](../f1_reciprocity_petersen_paley_20261130/README.md)
* The fifth leading staircase coefficient and fifth Gaussian even moment both instantiate $(2k)!/k!$ at $k=5$. This counts partitions of $2k$ labels into an unordered set of $k$ **oriented pairs**. It supplies a second natural $S_{10}$-set of size $N$. [THM-319, staircase 3-cycle independence polynomial](../../../01-canon/theorems/THM-319-staircase-3cycle-ip.md), [THM-1530, toral nullcone](../../../01-canon/theorems/THM-1530-the-toral-nullcone-and-the-extreme-weight-lagrange-proof.md)
* Other routes carry different data. Optimal four-query lists modulo query order give $36\cdot840=N$. A tournament wrapper gap gives $2D(3)=N$ where $D(z)=2z^3(z^2-1)(z^2-4)(z^2-2)$. Neither calculation provides a map to a Petersen graph. [Optimal query lists](../session87_four_vertices_enumeration_20261028/BLOCK_COMPRESSION.md), [tournament wrapper](../session330_hidden_composition_20261114/HIDDEN_COMPOSITION.md)

## A connected incidence graph with 30,240 vertices on each side

Take the labelled Petersen graphs on ten sites on one side and their possible ambient oriented perfect matchings on the other. A graph and matching are incident when the matching consists of graph edges and its tails and heads each induce a pentagon. Relabellings act on the entire correspondence.

Fix a matching and contract its five labelled pairs. Choose any undirected pentagon on those pairs for the tails. The heads must receive its complement inside $K_5$, since a repeated edge would close a square. Conversely these two complementary pentagons together with the five spokes always form a Petersen graph. Thus each oriented matching is incident with $5!/10=12$ graphs. The graph side is transitive and equinumerous, hence also has valency 12. There are $12N=9!$ incidences. The stabilizer of a graph is transitive on the ten graph sites, whereas that of a matching preserves the five tails. Consequently no equivariant bijection identifies the two sides.

The incidence graph is connected. In ground set $\mathbb Z/5$, realize the Petersen sites as two-subsets adjacent by disjointness. Set $E_i=\{i,i+1\}$ and let $F_i$ be the unique ground diagonal disjoint from $E_i$. The five $E_i\to F_i$ give an incident matching. The matching stabilizer acts transitively on its twelve incident graphs, since it acts as the full $S_5$ on pentagons of its pair indices. The graph and matching stabilizers together generate $S_{10}$: let $h$ swap ground letters 0 and 1, and let $k$ exchange directed pairs 0 and 1 without reversing them. Direct multiplication gives $(hk)^3=(\{0,4\}\;\{1,4\})$. Its conjugates by the ground $S_5$ include every transposition of intersecting two-subsets. Those transpositions generate $S_{10}$ since the intersection graph is connected. The orbit of this incidence under the generated group therefore reaches every incidence by walks. The choice among twelve possible graphs or matchings is the missing coordinate of the attempted identification.

## A sign statistic for any oriented perfect matching

Let $G$ be a simple $d$-regular graph of even order $n$ and girth at least five. Take any perfect matching $M$ and orient each matched edge. Give its tail sign $+1$, head sign $-1$, and let $F$ count **offmatching** edges joining opposite signs. Thus the balanced cut has size $C=F+n/2$. The orientation is imposed only on the matching. This statistic counts neither directed Hamiltonian paths nor the total number of graph orientations.

**PROVED.** For independent uniform flips of any fixed $M$,
$$
  \mathbb E F=\frac{n(d-1)}4,\qquad \operatorname{Var}(F)=\frac{n(d-1)}8 .
$$
Contract the matching. Between two contracted sites, two edges would have made a triangle or square before contraction. The quotient is therefore simple, $2(d-1)$-regular, with $m=n(d-1)/2$ edges. Fix a reference orientation. For flip signs $z_i$, the crossing indicators are $(1-\epsilon_{ij}z_i z_j)/2$ with fixed signs $\epsilon_{ij}$. Distinct products have covariance zero even when they share one flip. Adding the variances $1/4$ gives the claim. A choice of reference reversals changes the signs of the incident quotient edges, so the full signed quotient retains exactly the information required for the distribution. When $d$ is odd, summing degrees on the tails proves $F$ is even.

For the Petersen graph every perfect matching has a coherent orientation with $F=0$: its complement is a union of cycles of length at least five, and cannot be a ten-cycle (the verifier enumerates all six matchings). The contracted graph is $K_5$. Flipping $k$ pairs from a coherent orientation gives $F=k(5-k)$. The distribution on the 32 orientations of **each** matching is $0:2,\ 4:10,\ 6:20$. This accounts for the twelve incidences above.

For a diameter-two Moore graph of degree $d\in\{3,7,57\}$, let $r>s$ be its nonprincipal eigenvalues, satisfying $t^2+t=d-1$, from $A^2+A=(d-1)I+J$. The balanced sign vector $x$ satisfies $x^TAx=nd-4C$. Its two eigenspace components give
$$
 \|(A-rI)x\|^2=(r-s)(rn-x^TAx),\qquad
 \|(A-sI)x\|^2=(r-s)(x^TAx-sn).
$$
If $d$ and the subtracted eigenvalue have opposite parity, every coordinate on that left side is an odd integer and the norm squared is at least $n$. At degree seven, $(r,s)=(2,-3)$ yields $65\le C\le125$. At degree 57, $(r,s)=(7,-8)$ yields $40625\le C\le(65-1/15)3250/4$. The cut is odd, hence
$$
 \boxed{39000\le F\le51132,\quad F\ \text{even}.}
$$
Equality at the lower degree-57 endpoint requires and suffices for every vertex to have exactly 25 neighbors on the opposite shore (24 offmatching). For every fixed matching the mean and variance are 45,500 and 22,750. Neither endpoint is asserted attainable there.

**First gap at degree 57.** Every attainable $F$ either equals 39,000 or is at least **39,008**. At 39,008 the graph would have to contain an induced 8-regular bipartite graph on $60+60$ vertices.

To see this, write $F=39000+2j$ and $y=(A-7I)x/2$. The Moore identity gives $Ay=-8y$, and the spectral identity gives $\|y\|^2=30j$. The vector is integral with coordinate sum zero. For a nonzero such vector let $W$ be its total positive mass, also its total absolute negative mass. Change the overall sign to put $M=\max |y_v|$ at a positive vertex $u$. Its negative neighbors have mass at least $8M$. Each such neighbor $v$ sees positive mass at least $8|y_v|$, including $M$ at $u$. No two of them share another positive neighbor, by girth five. For $M\le8$ this gives
$$
 W\ \ge\ M+\sum_{\substack{v\sim u\\y_v<0}}(8|y_v|-M)
 \ \ge\ M+8M(8-M).
$$
If $1\le M\le5$, the right side is at least 57, hence $\|y\|^2\ge2W\ge114$. For $M\ge6$ use $W\ge8M$ and $\|y\|^2\ge 2W+M(M-1)\ge126$. This excludes $j=1,2,3$. At $j=4$, squared norm 120 forces $M=1$ by the same inequalities (for $2\le M\le5$, $W\ge98$). Each sign occurs 60 times. Each positive site sees at least eight negative sites, and each of those sees at least seven other positive sites, all distinct. Nine negative neighbors would use at least $1+9\cdot7=64$ positive sites. Thus every positive vertex has exactly eight negative neighbors and zero positive neighbors, and the sign-reversed conclusion holds as well. Since $y_v=x_v(25-c_v)$, where $c_v$ is the number of opposite-shore neighbors in the original sign cut, the 3,130 remaining sites all have $c_v=25$.

Equivalently the two signs at this first possible excess form the points and lines of a symmetric $60_8$ configuration, of deficiency three. Each positive vertex reaches 56 of its 59 positive peers inside the configuration; join the other three to it to form a cubic graph $D$. The negative shore has the dual cubic graph. An outside vertex touches $t$ positive and $t$ negative vertices because $Ay=0$ at that vertex. Its $t$ positive vertices form a clique in $D$, since no two can also share an internal neighbor. Each edge of $D$ belongs to exactly one such clique by diameter two. Thus $t\le4$, and the exterior simultaneously partitions the edges of the two cubic graphs into cliques of matched orders. Writing $n_t$ for the numbers of exterior vertices of each type gives
$$
 n_2+3n_3+6n_4=90,\qquad
 n_1=2760+3n_3+8n_4,\qquad n_0=280-n_3-3n_4 .
$$
These follow by counting the 90 edges of $D$, the $60(57-8)$ edges from the positive shore to exterior vertices, and the 3,130 exterior vertices. They are conditions on embedding the configuration into the Moore graph. For the incidence terminology see [Abreu, Funk, Labbate and Napolitano, sections 1–2](https://msp.org/iig/2010/11-1/iig-v11-n1-p07-p.pdf).

A hypothetical degree-57 graph would admit a matching to which this applies. Every nontrivial cut has at least $d$ edges: for the smaller shore of size $t\le d$, simplicity gives $t(d-t+1)\ge d$; for $d<t\le n/2$, the Laplacian bound gives $(d-r)t(n-t)/n\ge (d-r)(d+1)/2\ge d$. After deleting any nonempty vertex set $U$, each odd component sends at least $d$ edges to $U$. Their number is at most $|U|$, so Tutte's one-factor theorem applies. The same proof works in degrees three and seven.

## The exact Hoffman–Singleton spectrum

**PROVED with FINITE-EXACT inputs.** Over all oriented perfect matchings of the Hoffman–Singleton graph, the attainable values are exactly
$$
       \{40,42,44,\ldots,96\}\ \cup\ \{100\}.
$$
The spectral bounds and parity above leave only 98 to exclude. The verifier gives a matching and orientation for each positive witness, using just two underlying perfect matchings. It also certifies the coordinate normalization in the proof below.

Suppose even a balanced cut of size $C=123$ existed, and put $y=(A+3I)x/2$. Then $y$ is integral, has sum zero, satisfies $Ay=2y$, and has squared norm 10 by the spectral identity. If $M=\max|y_v|$, reverse the overall sign to put $+M$ at a chosen site. Its neighbors sum to $2M$, and the remaining sites sum to $-3M$. Hence $6M\le\sum |y_v|\le10$, so the support is five $+1$'s and five $-1$'s. Each positive site has at least two positive neighbors. A graph of girth five on five vertices with minimum degree two must be a pentagon. Its vertices thus have exactly two positive neighbors and zero negative neighbors. The negative sites similarly form a pentagon, with no edges between the two pentagons.

In the Hoffman–Singleton presentation the left sites $(i,a)$ form rows with steps $a\mapsto a\pm1$, the right sites $(j,b)$ form columns with steps $b\mapsto b\pm2$, and cross edges have $b=a+ij$, all over $\mathbb F_5$. Any ordered pair of pentagons with no edges between them admits such a presentation with positive row 0, negative row 1. Here is the exact normalization check: enumerate all 1,260 pentagons $P$. In each case the vertices outside $P\cup N(P)$ form four pentagons and its 25 external neighbors form five. The matching from $P$ to each of the five transports its cyclic order to the other sheet. Transport the labels back through one chosen column to the other four rows. For each of the four candidate negative rows the verifier constructs indices $i,j$ and checks every cross edge $b=a+ij$ and both step rules. This covers all $1260\cdot4=5040$ ordered pairs.

Write $s_i$ for the sum of the five $x$-signs in row $i$, and $T$ for the sum on the other sheet. Summing $(A+3I)x=2y$ over row $i$ gives $5s_i+T=10(\mathbf1_{i=0}-\mathbf1_{i=1})$. Hence $s_i=k+2(\mathbf1_{i=0}-\mathbf1_{i=1})$ for some integer $k$. In column $j$, multiply each vertex equation by its label $b$ and sum modulo five. The $3I$ and two internal pentagram terms have total coefficient $3b+(b+2)+(b-2)=0\pmod5$ at each site. This leaves
$$
    0=\sum_{i,a}(a+ij)x_{i,a}\pmod5.
$$
Subtract column 0 from column 1. This forces $0=\sum_i i s_i=-2\pmod5$, the contradiction. The forbidden cut does not require the extra perfect-matching condition.

**Reproduction.** Run `python3 05-knowledge/results/moore_30240_two_center_function_20261203/arith_check.py` from the repository root. The finite universes are the six Petersen matchings, 32 orientations per matching, the stated Hoffman–Singleton witnesses, and all 5,040 ordered pairs of anticomplete pentagons. No enumeration of the entire Hoffman–Singleton perfect-matching set or of degree-57 graphs is required.
