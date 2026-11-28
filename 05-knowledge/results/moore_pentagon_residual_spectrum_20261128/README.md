# Moore pentagon neighborhoods: packing, spectrum, and exact residual constraints

## One cross-edge count determines the entire common-partner count

Eliott's 20:48 UTC question concerned cycles that can coexist. The 20:51 UTC answer found four Hoffman–Singleton common-partner counts. One linear formula gives all four. [Prior packing note and replay](https://github.com/eliottcassidy2000/math/commit/ded8a102b13a7dba763b578ed2efecbf8a94e4f2)

Let d be the degree, C and D be disjoint pentagons, m be the number of edges between them, r=d(d−1)²/2 the pentagons per vertex, c the total pentagons, and b the disjoint partners per pentagon from the prior note. Cross edges form a matching because two neighbors in the opposite pentagon are at distance at most two and would make a triangle or quadrangle. The number of pentagons meeting both C and D is 25(d−3)+(d²−7d+14)m. Thus their number of common disjoint partners is
K+Lm, where K=2b−c+25(d−3), L=d²−7d+14.

Proof by inclusion-exclusion over subsets that meet both C and D. For mixed subsets of size two, sum the pentagon codegrees to get 25(d−1)+(d−1)(d−2)m. For size three, edge-plus-isolated is completed once, a two-edge path d−1 times, and an independent triple never. For each vertex on either side the five adjacent pairs on the other side contribute 5, with an extra 2(d−1) when that vertex is matched, counting also the nonadjacent pairs through its matched vertex. The sum is 50+4m(d−1). For size four a completion is equivalent to an induced 3-path. The 1+3 and 3+1 splits give 4m. The 2+2 split gives another 4m from paths with one cross edge. It also gives p paths with two cross edges, where p is the count of pairs of cross edges whose endpoints are adjacent on exactly one side. The same p counts all mixed pentagons supported entirely on the union, because they use two cross edges and then a length-one and length-two path. Thus the size-four p and size-five p cancel.

For Hoffman–Singleton the expression is 458+14m. It agrees on all 509,670 disjoint pairs in the replay in this folder. Each pentagon has m=0,1,2,3,4,5 partner counts (4,0,400,400,0,5). Structurally its neighbor half and complement are each five disjoint pentagons by Hafner. The cross match to C identifies neighbor-half membership with a cross edge. A pentagon with only one vertex in either half would have its other four vertices on one opposite pentagon, and its lone vertex cannot have two neighbors there. The pure halves account for m=0 and m=5. The two mixed counts also follow from the moment formulas below. [Hafner's original Hoffman–Singleton construction and pentagon split](https://www2.math.ethz.ch/EMIS/journals/JACO/Volume18_1/np3862514r41w675.fulltext.pdf)

## Every degree-57 candidate has the same triple-packing count and millions of single-edge pentagon pairs

Fix C, let q=d−2, and sum over its disjoint partners D. Then S1=Σm=5q(r−d²+4) and S2=Σ binom(m,2)=15q³−10q²+5q.

For S1, each of the 5q outside neighbors x of C is attached to just one vertex of C. Inclusion-exclusion shows d²−4 pentagons through x meet C. The one-, two-, and three-vertex subset sums in C are (d−1)²+4(d−1), 2(d−1)+5, and 2. No larger subset can complete. Thus x contributes r−d²+4 choices.

For S2, two outside vertices x,y coexisting on a disjoint pentagon must attach at different sites i,j of C. Same-site pairs are nonadjacent and would force their common neighbor in C into their pentagon. If i,j are adjacent then all q² pairs x,y are nonadjacent, and each has q disjoint pentagons through it. If i,j are at distance two there are q matched adjacent pairs (each 3-path x–i–middle–j has a unique completion); each has q² disjoint pentagons. The other q²−q pairs have q−1 each. To see the latter three codegrees by inclusion-exclusion with C, the respective singleton, doubleton, and triple subset sums are (2,1,0), (2(d−1)+3,5,1), and (2,0,0). Subtract the first and third terms and add the second to the ordinary codegree. There are five choices of each distance type for i,j.

The number of unordered triple packings is c(bK+LS1)/6 because each packing contributes six ordered choices of its first two pentagons. This gives 83,763,120 for Hoffman–Singleton, agreeing with the repo, and **31,955,074,254,191,693,404,800** conditionally at degree 57. There K=57,233,348 and L=2864. At every pentagon S1=23,686,025 and S2=2,465,650. Since m≤2 binom(m,2) for m≥2, at least **18,754,725** of every pentagon's disjoint partners have exactly one cross edge. Hoffman–Singleton has zero such partners. The marked tournament transfer weights this coefficient by 16⁻³.

## The neighborhood of a pentagon gives a five-column construction test

From a fixed pentagon C, group its outside neighbors into five classes A_i by attachment to C_i. Each class has q=d−2 vertices. Between adjacent sites of C the classes have no edges by girth. Between each distance-two pair of sites the classes have a perfect matching by unique 3-path completion, as in the S2 proof. Thus the boundary graph is a q-fold lift of a pentagram. One circuit composes five matchings into a permutation of q labels. Every permutation cycle of length l produces a boundary cycle of length 5l. The known cases give one 5-cycle and five 5-cycles. Degree 57 has 275 boundary vertices, with permissible cycle lengths multiples of five summing to 275.

The vertices Y outside C and its boundary number q(q−1). Each gives one neighbor in every A_i by the unique common neighbor with C_i. Regard the Y vertices as rows of five symbols, one from each A_i. For distance-two sites i,j, their coordinate pairs run exactly once through the q²−q pairs outside the boundary matching. For adjacent sites of C, the forbidden perfect matching is the two-step transport in the boundary pentagram, as that pair of vertices already has a boundary common neighbor. Every other cross-class pair is nonadjacent with a unique common neighbor in Y. The replay checks every row and every forbidden pair across all 12 Petersen and 1260 Hoffman–Singleton pentagons.

If the boundary permutation is the identity, identify the same symbol along each boundary 5-cycle. The forbidden pairs then have equal labels in all ten column pairs. Add the q constant rows to get an orthogonal array OA(q²,5,q,2), equivalently three mutually orthogonal Latin squares of order q. For q=55, the product of arrays over F₅ and F₁₁ supplies that piece of the construction. It still leaves the edges within Y and their Moore constraints to be met. 

## Reduce construction to a graph on the 2970 five-column rows

Write $B$ for the boundary adjacency (the 55-fold lift of the pentagram), $X$ for the $2970\times275$ zero-one row-to-symbol incidence matrix, and $R$ for the unknown adjacency within the rows. For distinct rows the entry of $XX^T$ is zero or one, since no coordinate pair is repeated. Set $D_{yy'}=1$ if the two distinct rows disagree in all five columns, zero otherwise. Then a completion is equivalent to finding a simple 52-regular $R$ with
$$
RX=J-X(I+B),\qquad R^2+R-52I=D.
$$
The first equation means precisely that for each row, the 52 neighbors in each column use every label except its own and the two labels reached from that row via the boundary matching. These three forbidden labels are distinct: otherwise a row would use an excluded pair in the five-column array. The second equation says that two rows with a shared label use that label as their unique radius-two route, while two rows with no shared label must be adjacent or connected by a unique two-edge walk inside $R$.

For sufficiency, glue $R$ to the pentagon, its boundary and $X$. The boundary matchings and the forbidden-pair condition supply the routes for pairs involving the pentagon or two boundary symbols; the displayed equations handle the other pairs. An equivalent second check is that $R$ has neither triangles nor quadrangles. In fact, the first equation rules out any $R$ edge or $R$ two-path between two distinct rows sharing a label. When $R$ has girth at least five all remaining off-diagonal entries of $R^2+R$ are at most one. Each row has $52^2=2704$ such walks/edges, and exactly $2970-1-5(54-1)=2704$ rows with no shared label, so all remaining entries are filled. This uses an equality of integer budgets, not a probabilistic coverage argument. A Boolean candidate can alternatively pass just the two displayed equalities modulo 2: the entrywise nonnegative off-diagonal and rectangular walk counts have the same row sums as their zero-one targets.

## The boundary cycle type forces the residual spectrum

Let $W$ be the 270-dimensional space of vectors on the boundary summing to zero in each of the five classes. Its orthogonal complement is the space of class-constant vectors, on which $B$ is an ordinary pentagram adjacency. The boundary matchings and the forbidden-pair condition give
$$
(X^TX)|_W=(56I-B-B^2)|_W .
$$
Indeed, the off-diagonal column blocks of $X^TX$ are $J$ minus a matching, and the matched entries are those of $B$ for distance one in the pentagram and $B^2$ for distance two. The diagonal block is $54I$; $B^2$ has diagonal 2. Since $B$ has eigenvalues between -2 and 2, this Gram matrix is positive definite on $W$. Thus $XW$ has dimension 270, is disjoint from the constants, and $R$ there is conjugate via $X$ to $-I-B$ on $W$.

The remaining dimension is $2970-1-270=2699$. The corresponding vectors are orthogonal to the constants and to the columns of $X$ (each column-class sum maps to the all-ones row vector). On that space, $R^2+R=56I$ by the second construction equation. The eigenvalues there are 7 and -8, with multiplicities 1454 and 1245: the trace on the constant space is 52, the trace on $XW$ is -270, and the full trace is zero. In particular the complete residual spectrum is fixed by the cycle lengths of $B$, not by arbitrary choices of completion.

Let $f$ be the number of boundary 5-cycle components, i.e. fixed points of the monodromy. For the fixed original pentagon let $a_j$ count disjoint pentagons joined to it by exactly $j$ cross edges. Then $a_5=f$, since those pentagons lie entirely in the boundary. The pentagons with no cross edge lie entirely in $R$. With no triangles, every closed walk of length five is a pentagon traversal. The trace of $(I+B)^5$ on $W$ is
$$
51(275-5)+10(f-1).
$$
For a disjoint union of cycles of lengths divisible by 5, the traces at powers 0, 1, 2, 3, 4, 5 are respectively its order, zero, twice its order, zero, six times its order, and ten times its number of 5-cycles. Subtract the class-constant pentagram contribution. Consequently
$$
a_0=\frac{52^5+1454\,7^5-1245\,8^5-51(270)-10(f-1)}{10}
    =36{,}383{,}149-f.
$$
Combining this with the first two cross-edge moments gives the complete profile up to just two local integers:
$$
\begin{aligned}
a_0&=36{,}383{,}149-f, & a_5&=f,\\
a_1&=18{,}933{,}750-a_4, &
a_2&=2{,}286{,}625+3a_4+5f,\\
a_3&=59{,}675-3a_4-5f. &&
\end{aligned}
$$
Here $0\le f\le55$ and $3a_4+5f\le59{,}675$. In particular every hypothetical pentagon has at least **18,913,859** single-edge disjoint partners, improving the two-moment bound above. The Hoffman–Singleton count zero cannot persist at degree 57. The scope is conditional: these rules narrow the missing graph's construction, not its existence.

Replay: run `node replay.js` to check every pair and the row-transport equations on the known Moore examples and the exact conditional arithmetic. The next design constraint is to choose row edges jointly: a candidate edge services five slots at each endpoint, so covering permissible labels without repeating a pair of contacts is a genuine coupled search.
