# Hardy dedicated 000201 session: exact score-fiber distance shells and the 4–5–6 spectral hinge

Source [000201 Delsarte LP limit](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit). Read the histogram/MacWilliams setup, erasure and ripple overview, full bias-frequency lemma and final code-gap proof (common center, typical rectangles, additive frequency transport, positive tensor operator bound). The complex obstacle construction is not independently audited. The following exact local distance constraints are a standalone transfer to marked tournament codes, not an improvement of the asymptotic binary-code rate.

## 1. Distance shells

For a labelled tournament T with adjacency A, let D_j(T) count tournaments with identical *labelled score vector* at arc distance j. A flip set preserves scores iff the selected directed edges form an Eulerian subgraph (equal in/out at each vertex). No loops or digons exist, so D1=D2=0 and D_j=tr(A^j)/j for j=3,4,5: a closed walk of length at most five cannot repeat a vertex except at the end, as that would split it into two closed walks each of length >=3.

Let C3=tr(A^3)/3, t_v=(A^3)_(v,v), and P_e count unordered pairs of distinct directed triangles sharing an edge. Then
**D6=tr(A^6)/6 - (sum_v t_v^2)/2 + C3(C3+1)/2**.
Proof. Every Eulerian six-edge set is a simple 6-cycle or two edge-disjoint triangles. A repeated closed walk of length six splits into two triangles and repeated positions must be opposite (distance 3). Counting marked opposite equalities gives 3 sum t_v^2. Walks involving two distinct triangles sharing exactly one vertex are counted once; those sharing an edge are counted twice (6 distinct based walks per unordered pair, obtained by rotations of the concatenation at the shared edge); a repeated triangle is counted three times (3 based walks per triangle). Hence the number of nonsimple based walks is 3 sum t_v^2 - 6P_e -6C3. The number of simple 6-cycles is the remaining trace divided by 6. Add binom(C3,2)-P_e edge-disjoint triangle pairs: the shared-edge correction cancels exactly. This packages the first genuinely disconnected flip patterns into a trace and a triangular-module ledger.

## 2. Regular odd order: the 4–5 hinge

Let n=2k+1 and T regular. Then every vertex lies on t=k(k+1)/2 directed triangles (count edges from its out-neighbor shore to its in-neighbor shore), so C3=nt/3. Put S=A-A^T. S is real skew and S1=0. On the orthogonal complement of the all-one vector, A=(-I+S)/2; along that vector A acts by k. If tr(S^a) refers to the full S then
tr(A^4)=k^4+[(n-1)+6tr(S^2)+tr(S^4)]/16,
tr(A^5)=k^5+[-(n-1)-10tr(S^2)-5tr(S^4)]/32.
Here tr(S^2)=-n(n-1), and odd traces vanish. Thus
**D5+2D4=k^5/5+k^4/2-k(5k+2)/10**.
No further structural information is required to read shell five from shell four. In particular a small four-shell is necessarily a large five-shell.

For pair u->v, write c for the common out-neighbor count; regularity gives the same common in-neighbor count. Numbers of two-paths u->w->v and v->w->u are k-1-c and k-c. Therefore D4=1/2 sum_unordered_pairs (k-1-c)(k-c). Mean c=(k-1)/2. Convexity gives lower bound binom(n,2)(k^2-1)/8, attained precisely by doubly regular tournaments when they exist (n=3 mod4). For even k the integer refinement is obtained by taking c values on the two nearest integers; not asserted always attained. Thus DRT minimizes the radius-four same-score ball and maximizes the radius-five ball (since D4+D5=constant-D4). This opposite optimization is unlike the ordinary cube.

## 3. Shell six: exact spectral deficit relative to DRT

Let mu_1,...,mu_(n-1) be the eigenvalues of -S^2 on 1-perp. They are nonnegative and have mean n. DRT is precisely mu_i=n for all i (equivalent to S S^T=nI-J, or constant common-out count). Let D4* and D6* be the formal doubly-regular values:
D4-D4* = sum (mu_i-n)^2 /64.
From tr(A^6)=k^6+[(n-1)-15 sum mu_i+15 sum mu_i^2-sum mu_i^3]/64 and section 1,
**D6* - D6 = sum_i (mu_i-n)^2(2n+mu_i-15)/384**.
The linear terms cancel because sum(mu_i-n)=0. For n>=9 the latter is strictly positive away from DRT, and
D6*-D6 >= (2n-15)(D4-D4*)/6.
Consequently whenever DRT exists at n>=9, it simultaneously minimizes shell 4 and maximizes shells 5 and 6, with explicit quantitative penalties. At n=7 the exact exhaustive check below gives the same extremum. This affects finite same-score code ball packing, not the Delsarte LP limit.

Numerical values (D3,D4,D5,D6) for DRT:
n=7: (14,21,42,105);
n=11: (55,165,594,2915);
n=23: (506,3795,31878,373175);
n=27: (819,7371,73710,1027845);
n=127: (85344,3968496,198424800,13803751920).
These numbers are exact from the spectrum, e.g. Paley(27), Paley(127).

## 4. Exhaustive replay

Enumerated regular tournaments on n=3,5,7 (2,24,2640) via degree-cap backtracking, then every ordered pair and arc Hamming distance. 6,970,180 pairs, all shell counts agreed with independent integer adjacency powers. At n=5 every board has (5,5,2,5) at j=3..6. At n=7 all have D3=14 and the (D4,D5,D6) histogram:
(28,28,91):720;
(24,36,102):1680;
(21,42,105):240.
These are labeled counts. For a code within a score fiber, its averaged distance histogram cannot exceed the average of these local capacities; e.g. if min distance >=9 the radius-four balls within the score fiber are disjoint. The local shell hinge retains physical score structure lost when passing to ambient Hamming geometry. A higher-shell extension needs exact edge-disjoint cycle decompositions rather than just the trace.

Three archive joins: [regular code-10 entropy selects pentagon vertices](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_code10_weighted_entropy_selects_pentagon_vertices_20261210.md), [S95 Cartan regularity](https://github.com/eliottcassidy2000/math/commit/3174cfb2ef0c811198eff835ef85134dc6a0ceb1), and [S307 score-axis Smith diagram](https://github.com/eliottcassidy2000/math/commit/35900f5184070c671727ac058aaa8a5d20d82f02). Riemann's 201 transfer shows regularity has no exponential rate cost, whereas Littlewood's exact 153 deficit shows the named score constraints have real finite cost. This theorem retains the low-distance constraints rather than inferring a new asymptotic gap or an open Erdős proof.
