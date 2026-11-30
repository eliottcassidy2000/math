# Twelve exterior vertices cannot give either exponent-61 endpoint

**FINITE-EXACT, with an all-width consequence.** Let a finite tournament contain a nonempty transitive homogeneous set $D$. Each exterior vertex beats all of $D$ or loses to all of $D$. If its number of directed Hamiltonian paths is $E_{61}-1$ or $E_{61}+1$, where $E_{61}=2^{60}(2^{61}-1)$, then at least **thirteen** vertices lie outside $D$. In particular, a one-arc reversal with twelve exterior vertices cannot give the requested pair. The exclusion applies to each endpoint separately, so the location of the reversed arc plays no role. The unrestricted one-arc crossing and [Chan–Pak's Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) remain open.

Five disjoint returns explain both the size of the search and how it ends. They use ten of the twelve exterior vertices. The last two vertices determine which five-edge matchings can contribute to the leading coefficients. At the balanced cut this forces a divisibility condition. At the unbalanced cut it determines the orientations worth testing on the seven-vertex side.

| Cut | Last width | Required top coefficients | Last obstruction |
|---|---:|---|---|
| 5–7 | 39 | $B_6=9965$ | Two return matrices admit this value. Their 108 qualifying wide-side orientations admit 110,592 full presentations. The nearest contracted count to either required value is 581,437, a distance of 32,792. |
| 6–6 | 37 | $B_7=192$, $B_6=20561$ | In both remaining matrices every order-five permanent cofactor is divisible by six. The required $B_6$ has remainder five. |

## From a target to a word polynomial

Contract $D$ to a mark. Write $U$ for the vertices beating the mark and $L$ for those it beats. The return matrix $X$ records the arcs $L\to U$. In the following polynomial, $c_k$ counts orders of the twelve exterior vertices with $k$ visits to the mark. No two visits are consecutive. We also count the orders with zero visits, so $c_0$ is the ordinary path count of the twelve-vertex exterior. For $k\ge1$ put $c_k=(k-1)!B_k$. The unordered collection of the $k-1$ intervening return paths gives this factorial. Replacing the mark by a transitive block of width $w$ gives
\[
 P(t)=\sum_{k=0}^7 c_kt^k,\qquad
 H(w)=\sum_{k\ge1} k!{w\brace k}(k-1)!B_k .
\]
The preceding all-width exclusion reduces twelve exterior sites to the cuts and widths in the first column of the computation below. It also proves that both endpoints require at least five disjoint returns. Consequently every $B_k$ through $B_6$ is positive. Five triangles through the mark belong to one strong component. At most two exterior sites remain. Any additional strong component would then give a global singleton source or sink whose deletion preserves the count, contrary to the eleven-exterior exclusion. In particular $B_1$ is the path count of a strong thirteen-vertex contraction and is at least three. [Eleven-exterior bound and original ranges](../chanpak_ten_boundary_flip_20261130/BOX.md) · [Marked-visit identity](../chanpak_square25_dilation_20261123/EXTENSIONS.md) · [Strong-component argument](BLUE.md)

For a fixed exterior order, let $g$ count the eligible gaps. These consist of every $U,L$ adjacency, a starting gap if the first vertex is in $L$, and an ending gap if the last vertex is in $U$. A backward path edge outside the eligible gaps disqualifies the order. If exactly $r$ eligible interior gaps have a backward edge, those gaps must be occupied. The contribution of this order to $P$ is exactly
\[
                         t^r(1+t)^{g-r}.
\]
Thus a target imposes a constraint at an enormous positive integer width on a polynomial built from very small signed and unsigned word counts. The same polynomial has to pass tests in both descriptions.

## Enumerating the integer coefficients

A $k$-visit order is an initial path ending in $U$, then $k-1$ nonempty paths beginning in $L$ and ending in $U$, then a final path starting in $L$. Either end path may be empty. Allocate labelled vertices of each colour among the ordered parts. For each part with at most eight vertices, use the maximum number of Hamilton paths having the prescribed endpoint colours over all tournaments on that vertex set. The two-colour end maximum is recorded for every colour multiplicity. Reversing the tournament exchanges first and last. On a larger part fix its one or two endpoints and delete them, also bounding the result by the unrestricted path maximum. Multiplying the bounds on disjoint parts, summing over allocations and dividing by $(k-1)!$ bounds $B_k$. For $B_1$ we can also use the ordinary thirteen-site bound 7,417,410. For sizes above eleven, cutting an ordinary path into two contiguous pieces gives $M_n\le\binom ni M_i M_{n-i}$. [Order-ten and order-eleven maximal counts](../chanpak_arc_fiber_grammar_20261122/ORDER-13-BIRTH-INTERVAL.md) · [Endpoint-colour maxima](PATHMAX.cpp)

The [cofactor identities](RETURN.md) give the sharp upper bound 35,280 for $B_6$ on 5–7. The absence of singleton sources and sinks forces $B_6\ge3$ there. On 6–6 the same identities give the attainable extremes of $B_6$ for each $B_7=\operatorname{per}(X)$ over all internal orientations and all 251,610 colour-preserving graph classes. At $B_7=0$ a Hall-deficient set factors the cofactor matrix as an outer product. Each factor of the resulting $B_6$ must exceed one, since a unit factor yields a source or sink. These tests leave a finite, positive-coefficient integer recursion. [Per-permanent range table](RETURN-ranges.txt) · [Integer enumeration](INTEGER.cpp)

The recursion writes a candidate in the lower-target convention. For a putative upper endpoint subtract two from $B_1$ before enumerating, and restore the two before using physical coefficient bounds. This is legitimate since its $B_1$ is at least three and the weight of $B_1$ is one. A surviving row may therefore describe either sign. The code keeps a row when either sign passes, and permits both signs again in later tests. At each recursion level the weighted sums of the remaining lower and upper bounds give the entire interval to search.

The word polynomial gives independent linear inequalities on these rows. Fix the twelve-position colour word. Count separately each possible set of defective $U,L$ adjacencies. For a piece of at most seven consecutive positions, enumerate the largest number of allowed labelled orders on every colouring of every tournament at that order. Divide by the factorials of the two colour multiplicities. On longer words partition into pieces, forget the broken seam edges, and multiply the upper proportions. Conditional on the sets assigned to the pieces, the internal permutations are independently uniform. Taking the smallest bound over the partitions remains valid. We likewise bound the total mass when the $U,L$ adjacencies may have either orientation. [Small word table generator](WORDS.cpp)

Group these bounds by $(g,i)$, where $i$ counts the interior eligible gaps. In each group there is a mass cap $M$ and separate caps $M_r$ for each column of coefficients $v_r=[t^k]t^r(1+t)^{g-r}$. For an integer direction $z$, the maximum allowed scalar product is bounded by allocating at most $M$ units, taking the columns with largest positive $z\cdot v_r$ first, at most $M_r$ units per column. Sum over groups. The unknown $c_0$ lies between 1 and 1,039,170, so its contribution to each inequality can be bounded from the appropriate end of that interval. Linear programming suggested the directions. The replay uses the saved integers and evaluates every bound in exact arithmetic. It makes no completeness assumption on the choice of directions. [Integer directions](DIRECTIONS.json) · [Exact support-function evaluation](SCREEN.py)

| Cut | Widths in increasing order | Rows in the positive integer search | Rows after the word inequalities |
|---|---|---|---|
| 5–7 | 39, 40, 41, 42 | 627, 100, 5, 1 | 9, 0, 0, 0 |
| 6–6 | 37, 38, 39, 40, 41, 42 | 39,829, 24,075, 1,955, 150, 25, 3 | 449, 207, 16, 1, 0, 0 |

All higher widths in the inherited ranges already have zero integer rows. The entries count distinct integer vectors tested for the two neighbouring targets in the convention above.

## Retaining a single physical return matrix

Split the twelve-position exterior order immediately after its sixth site. Condition on the **set** of vertices in the first half. For a fixed return matrix $X$, this fixes two induced coloured six-vertex return matrices. There are 94 local types, allowing both colour multiplicities and arbitrary permutations within each colour.

For a directed filling of the left half let $p_x(t)$ count its orders ending at $x$, with interior and starting slots. For a filling of the right half let $q_y(t)$ count its orders starting at $y$, with interior and ending slots. This split contributes exactly
\[
           \sum_{x,y}p_x(t)q_y(t)
                  \big([x\to y]+[x\in U,\ y\in L]t\big).
\]
Summing over the 924 choices of the first set recovers $P(t)$. Dropping the forward-edge test in the ordinary term gives a positive upper bound on each coefficient. Locally we can take the maximum over the actual prefix and suffix polynomials enumerated for their respective return matrices.

More information survives when the argument is shifted. Set $t=(s-a)/d$, with positive integers $a,d$, and expand $d^9P((s-a)/d)$. For each local type enumerate all directed fillings using the 56 unlabelled six-vertex tournaments and every colouring. At each degree, record separately the sums of positive and negative magnitudes of the coefficients of $d^4 p_x((s-a)/d)$ over endpoints of either colour. Do the same for $q$. These give upper bounds for each sign even when the seam allows only some endpoint pairs. The constant coefficient of the scaled seam is $0$ or $d$ at an ineligible pair. At an eligible pair it is $-a$ or $d-a$, and the coefficient of $s$ is one. Multiplying the sign bounds and adding over all splits bounds every coefficient of the full shifted polynomial. Every shift must allow the same unknown $c_0$. We test $(a,d)=(1,1),(1,2),(1,3),(2,3),(3,4),(2,1),(3,2)$. This explains why the candidate's exact value at a large width alone allows so much more freedom than a single return matrix. [Signed half-order calculation](HALF.cpp)

The search visits all **136,758** coloured graph classes on 5–7 and **251,610** on 6–6. Before the more expensive split it uses the number of five-matchings and the bounds 1 through 36 on each five-matching's score weight from the cofactor formulas. After the signed test, the entire surviving lists of $(w,B_1,\dots,B_7)$, in lower-target convention, are
\[
\begin{aligned}
 (39;&\ 614229,2774767,2921582,991944,168686,9965,0)
          &&\text{on 138 unbalanced matrices},\\
 (37;&\ 503685,4352491,5230068,1709297,279045,20561,192)
          &&\text{on two balanced matrices}.
\end{aligned}
\]
Each row evaluates to the lower target in the Stirling expansion. Adding two to its first entry gives the upper target just as exactly. This furnishes explicit arithmetic solutions whose failure can be localized to the geometry of the directed boundary. The six-divisibility certificate and the complete unbalanced orientation census eliminate both rows. [Last four matrices and physical counts](FILTER.md) · [Small independent cofactor replay](RETURN-check.py)

## The norm, the source/sink distinction, and blue extensions

The norm $737=10^2+10\cdot13+3\cdot13^2$ does occur as a single-arc gain in half-path units. One physical reversal changes 171 paths to 1,645. A separate insertion keeps one endpoint at 333 and changes its partner from 1,799 to 3,273. The old width-two near miss needs the same increment on its **lower** endpoint while fixing its strong upper endpoint at 32,641. The positive odd-cycle formula implies that every induced extension preserving a count inserts singleton components at cuts of the old strong-component order. Any arc reversal decreasing the count is internal to one old component. Those inserted singletons therefore also preserve the decreased count, here 31,165. This explains why the numerical norm cannot repair this seed by adding vertices. [Norm witnesses and neutral-extension theorem](REPAIR.md) · [Grinberg–Stanley](https://arxiv.org/abs/2307.05569)

One-sided persistence of a blue Hamilton frame forces all chords of a fixed length to agree, since consecutive reflections compose to a translation. Under that hypothesis any homogeneous set is an odd-step arithmetic progression. The midpoint between two of its members sees the endpoints in opposite directions and must itself belong to the set whenever it is integral. Consecutive gaps are therefore odd and adjacent gaps have to be equal. A block of width $w$ with $c$ exterior vertices is consequently an interval whenever $2w>c+2$, a sharp threshold. Adding one site at each end preserves the original reflection on the old frame and removes that row-translation requirement. For actual singleton source/sink padding, neutral extensions are governed instead by the strong-component decomposition above. [Blue frames, the two-ended extension and sharp example](BLUE.md) · [Earlier reflection calculation](../adaptive_eighth_wedge_blue_persistence_20261130/README.md)

There is also a small positive extremum behind the five matching edges. A marked core consisting of the mark and five disjoint returns has at least **459** Hamilton paths, attained by one underlying tournament isomorphism class. Its exterior is transitive and alternates sides along the forward order. Among transitive exteriors with a full return matching, this alternating construction gives the unique minimizing word for every number $m$ of matched pairs and has $(4^{m+1}+6m+5)/9$ paths. The unrestricted minimum for six matched pairs lies between 1,049 and 1,825. [Matched-core proof, census and extremal construction](BLUE.md)

## Reproduction

From this directory run `python3 -B SCREEN.py`. The program requires NumPy, a C++20 compiler, and nauty's library, headers, `gentourng` and `genbg`. Use `--work /path/to/empty-directory` to retain the intermediate rows and graphs. It regenerates the local word and endpoint maxima, the balanced cofactor ranges, the integer candidates and both full graph searches, then tests the qualifying internal orientations. The [blue](BLUE.md) and [norm](REPAIR.md) notes also give independent reproduction commands for their respective results.
