# What the vertex perspectives determine

Fix the forward Hamiltonian path on positions $0,\ldots,n-1$. A tiling assigns a bit to each nonconsecutive pair. Reflection $R$ sends $ij$ to $(n-1-j,n-1-i)$, and complementation flips all free bits. A vertex's *view* is the vector of all incident free bits, keeping their position labels. There are two different experiments here. One can reveal several vertices of **the same tiling**, or retain a separate distribution at each vertex across **all tilings of a node**. The joint experiment can recover correlations lost from the marginal distributions.

The starting inputs are the standard [coloured line action and fixed-path fibres](../session130_blue_black_theorems_20261031/colored_incidence/REPORT.md), the [single-presentation component description](../presentation_counts_single_view_classes_rotation_inequality_20261020.md), and the [certified order-eight owner map](../metagraph_order8_20261023/README.md). The owner means below are one-coordinate Walsh data before summing the [distance Gram matrix](../merged_metagraph_distance_moment_constraints_20261020/PROOF.md). Counts retain multiplicity, including on ordinary classes merged with their converses.

## Four normalized frequencies identify all 3,528 nodes at order eight

**FINITE-EXACT.** For node $U$ and free coordinate $ij$, let $p_{ij}(U)$ be the fraction of its tilings in which $i\to j$. Every reading is normalized by the unknown node's own mass. The mass need not be supplied. Reflecting a coordinate leaves this number invariant on merged owners. The minimum number of fixed coordinate readings identifying the owner is as follows. The last column counts minimum menus after identifying reflected coordinates individually.

| Order | Merged nodes | Minimum readings | Minimum menus |
|---:|---:|---:|---:|
| 3 | 2 | 1 | 1 |
| 4 | 3 | 1 | 1 |
| 5 | 10 | 2 | 1 |
| 6 | 34 | 2 | 1 |
| 7 | 272 | 5 | 5 |
| 8 | 3,528 | 4 | 2 |

The order-eight choices are $\{02,04,13,24\}$ and $\{02,05,13,24\}$. Among the 12 coordinate orbits, the best one, two, and three readings distinguish respectively 2,992, 3,503 and 3,524 profiles. The finite lookup supplies an identity for a node whose frequencies have already been measured. It does not produce the owner map from the frequencies.

If one reads the **entire separate probability law** at position $i$, the numbers of distinct order-eight profiles for $i=0,1,2,3$ are 3,491, 3,514, 3,524 and 3,516. The other four are their reversals. Exactly 12 of the 28 pairs of positions identify all nodes from the two separate distributions alone. These numbers count exact rational laws and make no statistical sample-size assumption.

There are structural reasons the short chords occur in both winning menus. In the transitive ordered sum of singletons, replace three consecutive sites by $C_3$. Its ordinary class has one presentation, with only the chord across this triangle backward. Its merged owner includes the mirror. Thus any fixed coordinate menu distinguishing these nodes from the transitive node needs every one of the $\lceil(n-2)/2\rceil$ mirror orbits of chords of length two.

A second test family forces some longer chords. Two seven-site forward-bit masks 1283 and 2681 in lexicographic free-pair order have 45 ordinary presentations each, in which the numbers of forward length-two chords at the five positions are $(20,23,22,23,20)$ for both graphs. Their sorted outdegrees are respectively $(2,2,2,3,4,4,4)$ and $(2,2,3,3,3,4,4)$. Both multisets are invariant under reversing scores, so the graphs belong to distinct merged nodes. Insert either seven-site tournament in the same interval of an otherwise transitive singleton stack. Their short-coordinate frequencies still agree, and all differences are confined to the interval and its mirror. To see that the merged nodes stay distinct, observe that the seeds are strong (each has a spanning directed cycle, directly checkable from the two masks); the ordered strong component sizes and the score data of the unique seven-vertex component survive the embedding. There are $\lceil(n-6)/2\rceil$ interval orbits. For a fixed chord of length $d\ge3$, at most $7-d\le4$ seven-site intervals contain it, with zero if $d\ge7$. Identifying mirror intervals and mirror chords preserves this upper bound. For $n\ge7$, distinguishing just these two test families needs at least
$$\left\lceil\frac{n-2}{2}\right\rceil+
  \left\lceil\frac{n-6}{8}\right\rceil$$
coordinate frequencies. The order-eight menu attains this lower bound.

## The exact boundary at nine

**FINITE-EXACT.** At nine vertices all 16 reflection-inequivalent scalar marginals give **97,142** different vectors on the **97,144** merged nodes. Two pairs collide, one of mass 438 and one of mass 1,290. Each pair splits when given the whole law at position zero. Six scalar frequencies suffice to distinguish all 97,142 different marginal vectors; five menus attain this and no five-slot menu does. To prove minimality one can impose the four mandatory short-chord orbits first. The best four-slot and five-slot menus containing them have respectively 97,128 and 97,141 profiles. A menu identifying all distinct marginal vectors must distinguish the isolated short-triangle examples above.

In contrast, **two separate full vertex-view laws identify every order-nine node**, namely the laws at positions 2 and 3, in zero-based indexing. This is the only working pair up to reflecting either site individually. For necessity, fold positions to $0,1,2,3,4$. The supports of the four short-triangle changes are $0$–$2$, $1$–$3$, $2$–$4$ and a loop at 3. Both positions 3 and 2 are forced to cover these with two views. For sufficiency the replay computes one integer-valued function on each of the two star patterns. Their two exact rational expectations already take 97,144 distinct paired values, proving separation by the full distributions. The weights are a fixed deterministic lookup table. Distinct outputs certify distinct distributions regardless of how the weights were selected.

The native replay uses `gentourng` to generate all 191,536 ordinary representatives and visits all their 270,447,284 Hamiltonian words. Average the indicators of each coordinate and its reflected coordinate over the words. Automorphisms act freely on the words, so the result is the exact merged-owner frequency. There are 2,752 singleton frequency groups, 94,388 double groups and two groups of four ordinary classes. The [inherited order-nine class census](../../../04-computation/experiments/tiling_line_metagraph_n9_20261020_classes_n9.tsv.gz) gives 2,752 self-converse classes. Consequently every singleton accounts for a self-converse node, each group of two is one chiral pair, and each group of four represents two different nodes. An independent enumeration of the literal path masks within both exceptional groups recovers the masses and distinguishes their endpoint-star laws. Separately, among mass-two nodes the single-presentation stack grammar gives seven distinct owners and seven star profiles at nine, then twelve owners and eleven profiles at ten.

## All separate vertex laws can miss the partner, at every order from ten onward

**PROVED.** For every $t\ge2$ and $n\ge6t-2$ there are $2^{t-1}$ different merged nodes with exactly the same separate vertex-view distributions at **every** position, even if the Hamiltonian count, tiling mass and blue/black degrees are supplied. All these nodes have height $3^t$, mass two and two black incidences. Consequently no fixed or adaptive sequence of separate vertex distributions can identify all nodes for any $n\ge10$. This includes the entire vector of single-coordinate means; that weaker measurement already fails at nine. The order-nine census shows that ten is the first failure of identification by the full list of separate vertex laws.

Build $t-1$ mirror pairs of outer three-site blocks and a central interval of length $w=n-6(t-1)\ge4$. In each outer pair fill one block with a directed triangle and the other with three ordered singletons. At the center put a triangle at the left or right end and fill the remaining positions with singletons. Use the ordered sum between all components. The $t$ choices give a vector $z\in\mathbb F_2^t$. Each ordinary class has one normalized tiling, because each $C_3$ has three Hamilton paths in a single automorphism orbit. Its only backward bits are the short chords spanning its $t$ triangles. The ordinary classes are distinct by the positions of the three-site strong components. Reflection sends $z$ to $z+\mathbf1$. Hence the merged nodes are the $2^{t-1}$ complementary pairs. Both tilings are black and their literal lines are reflected twins.

Every vertex belongs to just one region where a bit of $z$ affects its view. On sampling uniformly from the node, that region's two views occur with equal probabilities, independent of the other regions' phases. Thus every single position has the same distribution at each node. For a joint measurement, choose one site per region at which the two views differ. Reading regions $a,b$ in the same sample determines $z_a+z_b$. A connected comparison graph on the regions recovers the node; a graph with $c$ components leaves $2^{c-1}$ nodes. Exactly $t-1$ such binary pair comparisons suffice and are necessary in this family.

**FINITE-EXACT.** At $n=10$ the two nodes have ordinary height nine. In their respective representatives the only backward coordinates are $02,35$ and $02,46$. The Hamiltonian counts of their literal antipodal partners are respectively **245** and **217**, with $245=5\cdot7^2$ and $217=7\cdot31$. Thus the lost correlation changes actual metagraph wiring. At $n=16$, the four nodes of height 27 have partner counts **12,275, 11,907, 10,939 and 11,363** in the lexicographic phase order beginning with zero. These are exact path counts by subset recursion.

## How many simultaneous vertex views detect line colour?

**PROVED.** Sample one tiling uniformly from all $2^m$ masks, $m=\binom{n-1}2$. There are $q=\lfloor(n-2)^2/4\rfloor$ two-element coordinate orbits under $R$. On each orbit take the XOR of its two bits. These $q$ discrepancies are independent fair bits, and the line is blue precisely when all vanish. The uniform starting tiling induces the uniform distribution on literal lines.

For a queried set of vertices $S$, let $h$ be the number of reflection pairs for which both coordinates have been seen. Exactly these $h$ discrepancy bits are fully known. The others remain independent and fair, because each involves at least one unseen bit unique to that pair. After seeing a nonzero discrepancy the posterior probability of blue is zero. Otherwise it is $2^{-(q-h)}$. A mismatching report occurs with probability $1-2^{-h}$. Equivalently the conditional entropy of the blue flag given the views is
$$2^{-h} H_2(2^{-(q-h)}),$$
where $H_2$ is binary entropy. Minimizing conditional entropy is exactly maximizing $h$ when $q>0$.

There is a sharp formula for **every budget**. Put $s=n-|S|$. The smallest possible number $u=q-h$ of unresolved discrepancies equals zero for $s=0,1$. For the other cases it is

| Unqueried sites | $n$ even | $n$ odd |
|---|---:|---:|
| $s=2a\ge2$ | $(a-1)^2$ | $(a-1)^2$ |
| $s=2a+1\ge3$ | $a^2$ | $a(a-1)$ |

To prove the formula, fold the path $0,\ldots,n-1$ by reflection and put $W=V\setminus S$. Let $r$ be the number of full mirror pairs in $W$. Put $c=1$ if the unique middle vertex of an odd path belongs to $W$, and zero otherwise. Temporarily include all pairs of sites, then count nonfixed pair orbits represented by at least one edge internal to $W$. Of its $\binom{s}{2}$ edges, $r$ are fixed; for the other internal edges the orbit is counted twice exactly when the edge lies in $W\cap RW$, a union of $r$ mirror pairs and $c$ middle vertices. Removing double counts and fixed edges gives $\binom{s}{2}-r(r+c)$. Now remove the represented nonfixed **spine** edge orbits. Each joins consecutive occupied layers in the folded path, with at most one orbit per consecutive pair. There are $s-r$ occupied layers, so at most $s-r-1$ such removals. This leaves
$$ u\ge \binom{s-1}{2}-r(r+c-1)\qquad(s\ge1).$$
Use the largest feasible $r$ and compare $c=0,1$. Equality follows by choosing consecutive layers with maximal complete pairs. For even $n$ take a central consecutive interval of $s$ sites, permitting one unpaired site at its boundary. For odd $n$ include the midpoint for odd $s$ with the nearest full pairs, and for even $s$ take consecutive complete pairs omitting the midpoint.

There are three consequences.

- At even $n$, every individual star is statistically independent of line colour. At odd $n\ge5$, only the central star carries any information on its own. For a noncentral single vertex the two edges of a reflection pair cannot both be in its star.
- Exact worst-case certification takes $n-2$ simultaneous views at even $n\ge4$, and $n-3$ at odd $n\ge3$. This is sharp even with adaptive queries: along a blue input, every unresolved discrepancy has an unseen bit that can be changed while retaining the same transcript. An outer-in nested schedule is optimal at all budgets for even $n$.
- At odd $n\ge5$ the best first query is uniquely the center. **Every best two-vertex coalition omits the center.** Indeed for odd $s=n-2\ge3$, maximizing $r(r+c-1)$ strictly requires $c=1$. Thus a sequence of greedily retained perspectives cannot maximize the information at both budgets. For adaptive sampling under the uniform prior, the set formula directly describes fixed coalitions; optimizing expected stopping time for an arbitrary adaptive rule is a separate objective.

## A tight joint entropy bound for the entire node

For any distribution on fixed-path boards let $X_i$ be vertex $i$'s view. Since every free coordinate occurs in exactly two stars, the entropy chain rule implies
$$\sum_i H(X_i)\ge2H(X).$$
For clarity, order the free coordinates arbitrarily and expand every star entropy. Conditioning on only earlier coordinates in that star gives at least the entropy conditioned on all earlier coordinates. Each global conditional entropy occurs twice. Equality holds exactly when the free coordinates are jointly independent. To see necessity, fix an edge $e=vw$. With $e$ last in a full ordering, equality forces $H(X_e\mid X_{E\setminus e})=H(X_e\mid X_{\mathrm{star}(v)\setminus e})$. In a second ordering place just the other $v$-star edges before $e$; the $w$-star now has none of its other edges before $e$, giving $H(X_e\mid X_{\mathrm{star}(v)\setminus e})=H(X_e)$. This holds for every edge, proving independence.

Under uniform sampling from one merged fibre of mass $M$, equality thus requires that the fibre be a coordinate subcube, since the support of a product is the product of the supports. A self-converse fibre has odd mass, so a coordinate subcube can only be a singleton. A chiral fibre is twice an odd number and so a subcube would have to be an edge. A two-member chiral fibre consists of a tiling and its distinct mirror, and those have equal Hamming weight, ruling out a cube edge. Therefore $\sum_i H(X_i)>2\log_2 M$ for **every** merged node with more than one tiling. Uniform sampling from the entire tiling cube attains equality. This defines the sampling law, the intrinsic repeated information and an equality criterion for one precise meaning of efficiency.

**Reproduction.** Run `python3 -B views_check.py` here with NumPy. The checker validates every coalition through $n=14$, directly enumerates all posterior probabilities through $n=6$, and tests every candidate menu through its first successful cardinality at each order 3–8. It uses the existing order-eight owner file, restricting to smaller tournaments by padding with ordered sources and reflecting at the smaller order before merging. It checks the seven-site seed by enumerating all vertex words and the ten- and sixteen-site partner counts by exact subset recursion. For the complete nine-site boundary run `python3 -B views_order9.py` here with nauty `gentourng`, a C++17 compiler and NumPy. It creates temporary files for the enumeration and removes them on exit. [Small-order and structural replay](views_check.py) · [Order-nine census](views_order9.py) · [Hamiltonian-word enumerator](views_order9.cpp)
