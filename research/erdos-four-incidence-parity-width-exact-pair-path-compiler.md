# Exact four-incidence parity compiler: both widths collapse on the same named path

2026-12-23. The completed crypto-notes lap is unchanged. This is a new research session prompted by the signed Tseitin discussion ([cut-walk theorem](https://github.com/eliottcassidy2000/math/commit/d587d282a88613697deb91c4171394b1ce51890a)), the graph pathwidth closure, and the concurrent odd-ring four-incidence construction. The following uses a **path**, not a ring; it removes odd-order and connectedness assumptions, extends to all finite abelian charge groups and positive read costs, and gives exact (not just upper) thresholds.

## Construction and theorem

Let H be any finite simple graph on named vertices 1,...,n, n>=2. Let A be a nontrivial finite abelian group written additively. Make two equations a_i,b_i for each vertex. Add a variable c_i between a_i and b_i and a variable d_i between b_i and a_(i+1) (i<n). These variables form the directed path a_1,b_1,a_2,b_2,...,a_n,b_n, with + at the entering end and - at the leaving end (or the opposite convention consistently). For each edge ij of H add one variable x_ij with coefficients +1 at a_i,a_j and -1 at b_i,b_j. Every variable has exactly two or four incidences. Put arbitrary prescribed charges on the 2n equations with total B != 0. Each variable has an arbitrary positive integer read cost w.

Write D_r for the set of variables in row r, and K=max_r sum_{e in D_r} w_e. A local family consists of normalized real signed measures (or probability measures) on every set U of total cost <=k, consistent under restriction and supported on every row whose entire variable set lies in U.

**Theorem. Both the signed and nonnegative first impossible budget equal K.** For unit costs this is exactly Delta(H)+2. In particular bounded arity four suffices to destroy the graph pathwidth/treewidth characterization even when the primal graph is of bounded degree, and the unique global row relation persists.

### Lower bound: all proper subsystems, not merely some

Set x_ij=0. The remaining equations are divergences of a path on 2n vertices. Any charges summing to zero are realized by prefix sums along this path, for every finite abelian A (no division). At budget k<K there is at least one row r_0 that cannot be contained in any allowed U. Modify only that charge by -B and solve. The Dirac measure on the resulting full assignment, restricted to every U, is simultaneously valid. This is a positive family, not just a signed one. Over F_2, the transpose kernel consists exactly of the two constant coefficient patterns: every path variable forces equality of adjacent equation coefficients. The all-row relation holds because every column sums to zero. The same equality statement holds for row coefficients over any field with our signed incidence.

### Upper bound: exact cancellation despite nonlocal columns

Process a_1,b_1,a_2,b_2,... . Let P_j be the coefficient vector obtained by summing the first j rows as formal integer vectors. Immediately after b_i all H variables and c variables cancel, and the only live variable is d_i (except at the final endpoint, when none remains). Immediately after a_i the live set is exactly the H-incident variables at i and c_i; the incoming d_(i-1) has canceled. Hence at each step support(P_(j-1)) union D_j equals D_j itself, with the empty endpoint understood. This is a much stronger budget statement than bounding all live columns by K.

Choose a character chi of A with chi(B)!=1. On any allowed U define the expectation of the product character corresponding to an integer vector whose support lies in U. At k=K, each row D_j is available. Its support constraint implies pointwise chi(row_j·X)=chi(charge_j), so consistency on D_j gives
    E chi(P_j·X) = chi(charge_j) E chi(P_(j-1)·X).
These are equalities for signed measures as well. Both P_0 and P_(2n) vanish, forcing 1=chi(B), contradiction. (One may equally use the binary Walsh transport on subset masks.) For unit costs each row has deg_H(i)+1 plus one path seam except at the path endpoints. At every i at least one of its two rows has both, so max row cost=Delta+2.

## Unbounded geometric mismatch with constant arity and degree

Let H be the m by m square grid for any m>=3. The primal variable graph J joins two variables if they occur in a common row. Its induced subgraph on x variables is L(H). Each row has size <=6 and each variable belongs to <=4 rows, so Delta(J)<=20. Yet J contains the (m-1) by (m-1) grid as a minor: for each grid vertex (i,j) with i,j<m, make a branch set from its outgoing right and down edges. These two L(H) vertices are adjacent. Branch sets are disjoint. Horizontally/vertically neighboring branch sets touch at the shared intermediate grid vertex. Extra adjacencies can be discarded. The grid has treewidth >=m-2: the row-plus-column crosses form a pairwise touching family of connected subgraphs, and any hitting set has at least m-1 sites (one missing row and one missing column would miss their cross). In a tree decomposition the subtrees of bags meeting the crosses pairwise intersect and hence have a common bag, which is a hitting set. Thus tw(J)+1>=m-1 and pw(J)+1>=m-1, while both true thresholds are exactly 6.

This is a stronger constant-degree separation than simply making H complete. For H=K_n the threshold is n+1; the primal contains L(K_n) and its pathwidth+1 is at least n-1+floor((n-1)^2/4) by the vertex-star interval argument. Both examples distinguish parity incidence from geometry; no lower bound on LS length or PSD feasibility follows.

## Exhaustive binary check

For every labeled simple H on n=2,3,4,5 (1,098 graphs total), computed all 2^(2n) subset-XOR states and checked that the only zeros were empty and full. Checked each of the 2n forward row-union costs and equality of its maximum with max row weight. Histogram by n of exact threshold:
[{"n":2,"hist":{"2":1,"3":1}},{"n":3,"hist":{"2":1,"3":3,"4":4}},{"n":4,"hist":{"2":1,"3":9,"4":31,"5":23}},{"n":5,"hist":{"2":1,"3":25,"4":227,"5":515,"6":256}}]

Reproduction: enumerate H masks, allocate one binary column per edge of H incident to the four doubled endpoints, then n private c columns, then n-1 path d columns. Build row bitsets R. Set P[0]=0 and P[S]=P[S without least bit] XOR R[least bit index]. Check kernel and max popcount(P[(1<<j)-1] OR R[j]). The analytic proof does not require this finite limit.

## Archive breadth and peer mechanism

- [May residue / phase / incidence synthesis](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/07-reflections/residue-phase-incidence-synthesis.md): explicitly separates incidence rank from the ordinary adjacency shadow. Here the unique relation is enforced by the path columns, whereas the primal adjacency can be an arbitrary graph line graph.
- [October paired native-stage energy](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/05-knowledge/results/collatz_paired_energy_20261015g.md): cancellation must occur in the same physical named target bins. The compiler cancels x_ij in a_i,b_i using the identical variable, never merely matching numerical counts. It is an exact discrete realization of that requirement, not an extension of the energy inequality.
- [September LRC14 rank-four two-appender control](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/07-reflections/lrc14-rank-four-two-appender-controls-20260902.md): keeping rank-four overlaps changes a scalar budget. Here incidence four is the exact point where graph search cannot model the parity cancellation; support geometry alone fails.
- Peer [signed Tseitin cut-walk](https://github.com/eliottcassidy2000/math/commit/d587d282a88613697deb91c4171394b1ce51890a) and the contemporaneous weighted finite-abelian closure show that ordinary incidence two is governed by graph search, with positive vs signed thresholds treewidth+1 vs pathwidth+1. [Kirousis–Papadimitriou, Searching and pebbling](https://www.sciencedirect.com/science/article/pii/0304397586901465) is the classical node-search theorem behind that comparison. The odd-ring four-incidence peer construction independently identifies the same obstruction, but its ring parity restriction is unnecessary with a private path. The reconstructed-port distance adversary in [this peer proof](https://github.com/eliottcassidy2000/math/commit/7a1697aaff7ab1310aa834c179c2721b791c1dbe) is yet another resource: adaptive reads versus simultaneous character support. These are not interchangeable.

The finite theorem suggests retaining exact row supports and signed multiplicities in any arithmetic tensor geometry gluing argument: replacing a named incidence map by the clique shadow can arbitrarily overestimate the cost. No open Erdős problem, Collatz, or absolute shtuka is claimed solved.
