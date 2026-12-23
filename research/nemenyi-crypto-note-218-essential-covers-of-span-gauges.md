# Essential hyperplane covers of prime-gap interval gauges: an odd/even dichotomy

2026-12-23. Reading ledger, Anthropic crypto-notes [000218](https://github.com/anthropics/crypto-notes/tree/main/notes/000218-cube-essential-cover-size): read README plus intro.tex, grow.tex, two.tex. The general real cube essential-cover theorem states ceil(n/2)+1, following Saxton's permanent criterion; the authors report a Lean formalization. The source's key steps are a zero-product polynomial, Hall matching, doubled-row cancellation control, and freezing variables of a crowded subfamily before growing it. Below is a self-contained restricted theorem for the actual coarse Gilbreath interval carrier. This is pure combinatorics, not a cryptographic security or attack result.

## Setup

Take n disjoint gauge blocks in a real tape with their adjacent pair sums fixed. In each block choose two feasible consecutive first-entry values (if necessary subtract the smaller value and normalize); their choice x_i in {0,1} changes successive entries by +x_i,-x_i,+x_i,... . Every physical interval sum is thus an affine function of x. A *span hyperplane* fixes one physical interval sum to one real value. An essential cover by such hyperplanes covers all 2^n gauge assignments, involves every x_i, and no plane is redundant.

The hyperplanes are statements about equality of a span sum to a chosen numerical threshold; this is NOT the read-count tariff. Two thresholds of the same physical interval can count as different hyperplanes without requiring two measurements.

### All even-length blocks

Exact minimum:
- n odd, n>=3: n;
- n even (including n=2), or n=1: n+1.

Moreover, for odd n>=3 every minimal size-n essential cover is precisely the set of pair-equality planes on a named Hamilton cycle of block variables. The number of such different covers is (n-1)!/2, ignoring duplicate physical realizations of the same affine equation.

Proof: an even block returns to zero coefficient in a prefix sum. Thus every physical prefix's nonconstant part is either zero or one x_i; all unary equations x_i=0,1 and pair equations x_j-x_i=c, c=-1,0,1, are available. Only these can appear nontrivially and intersect the cube. Each variable must occur in at least two planes: if it occurs only once, a witness vertex avoiding the other planes exists by essentiality; freely change that variable to avoid the unique remaining plane. Consequently m>=n by counting the at most two appearances per plane.

If m=n, every plane has exactly two variables, every variable appears twice. The resulting multigraph is 2-regular and must be connected. Indeed disconnected components have disjoint variables; a cover must have at least one covering component (else combine uncovered assignments), making the other components redundant. Thus the graph is a cycle, allowing a two-edge multicycle when n=2.

A plane x_j-x_i=0 is avoided when its endpoints differ. A plane with c=±1 is called a singleton plane: it covers just one of the two unequal assignments and is avoided when the endpoints equal. If the cycle has at least one singleton plane, choose all singleton edges to have equal endpoints if their number has the same parity as n; otherwise choose all but one to have equal endpoints. Require every other edge to have unequal endpoints. The number of unequal edges is even, so the cyclic assignment exists, and both its global complements satisfy every equality/inequality pattern. All equality planes are avoided; all chosen singleton planes are avoided. At most one singleton plane remains, and one of the two complements avoids it. Thus no cover is possible with any singleton plane. If every edge has c=0, the cycle covers precisely when n is odd. Removing one edge allows an alternating labeling along the remaining path, hence each plane is essential.

For even n>=2 use the n-1 equality planes along the path 1,...,n, together with x_n-x_1=1 and x_n-x_1=-1. An assignment avoiding the path planes alternates, and endpoints differ because n is even, so one closing plane covers it. Removing a path plane allows endpoints equal by making just that edge equal; removing a closing plane leaves one alternating assignment. All n+1 planes are essential. For n=1 use x_1=0 and x_1=1.

### All odd-length blocks

The exact minimum is n+1 for EVERY n>=1.

Indeed along the tape the prefix coefficient vector advances monotonically in each coordinate between block endpoints; within an odd block it oscillates between the previous spine vertex and the next, but a physical interval's coefficient may be -1 if both endpoints are inside that *same* block. Such an interval involves only that variable and may be multiplied by -1. Otherwise its endpoints lie in different blocks or outside them, each coordinate difference is 0 or +1. Hence every allowed span hyperplane admits nonnegative coefficients.

Here is the short nonnegative-coefficient argument from the source's Hall/freezing pattern, self-contained. If every k-plane subfamily involves at least k variables, Hall provides distinct variables, one for each row. The product of the affine left sides minus thresholds has a squarefree top monomial with positive coefficient, because all leading variable coefficients are nonnegative. On the Boolean cube replacing powers x_i^a by x_i cannot cancel this top-degree monomial. A nonzero multilinear polynomial cannot vanish on all vertices (induct on the last variable). Thus a cover has some k rows involving at most k-1 variables.

Choose a largest such deficient subfamily. If proper, it misses some vertex by essentiality. Freeze all its variables there; the remaining planes cover the residual cube, and their nonnegative coefficients again force a nonempty deficient subfamily on the free variables (including a possible constant-zero equation). Its union with the first family is an even larger deficient subfamily. Contradiction. The entire family therefore involves at most m-1 variables. Since it involves n, m>=n+1.

Conversely the entire span across all odd blocks has nonconstant part sum_i x_i. The n+1 planes fixing this sum to 0,1,...,n cover, use every variable, and each has witnesses not covered by any other.

## Meaning and checks

The unrestricted essential-cover threshold reported in 000218 is about n/2; the physically available interval forms need about n. The even-block model has a literal odd cycle advantage of one, and its extremizers are Hamilton cycles. On odd blocks, despite a much longer span possibly involving all variables, coefficient signs cannot cancel in the top monomial, so there is no odd-cycle saving.

Exhaustive check for all-even n=1..5 over all unary and pair hyperplanes, all subsets up to first essential-cover size: (n,min,count) = (1,2,1),(2,3,9),(3,3,1),(4,5,960),(5,5,12). 844,420 plane-family candidates tested. The n=3 and n=5 counts agree with (n-1)!/2. The full argument above is independent of these checks.

This is a cover theorem on a selected Boolean subcube of feasible integer gauge tapes, not a proof that all those assignments give cold Gilbreath outputs. A certificate whose affine equalities are exhaustive and essential must respect the physical support/sign restriction. In particular unrestricted cancellation-based cover estimates cannot simply be imported into the interval read model.

## Archive joins

* March S18e directed cycle anti-automorphism and even/odd fixed points (2ec04764): on the span gauge, the odd cycle's obstruction to a binary alternating labeling is exactly the cover mechanism, rather than an analogy based on n alone.
* March S26 W(-1/2) sign/tiling parity (ccee654c): a sign-based invariant detects one sector rather than all coordinates; here signs of the affine coefficients govern which top monomials can cancel.
* March S116n32 skip-2/skip-3 frustration at n=6 (d736b22b): the cyclic local frustration is a literal unsatisfiable equality-avoidance cycle in this different carrier. Hamilton cycles count the extremizers of the cover, not tournaments themselves.
* Peer 1554a16e realizes a complete projective Rule90 signature bank on adjacent prime pairs with independent positive parity choices. The physical interval forms on the same pair gauges impose this new essential-cover price, distinct from its XOR read threshold.

Ledger continues with [000215 modulo orientations](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks), [000216 cubic bisection](https://github.com/anthropics/crypto-notes/tree/main/notes/000216-cubic-bisection-tree-bound), [000217 hypercube slicing](https://github.com/anthropics/crypto-notes/tree/main/notes/000217-hypercube-slicing-lower-bound): README read, full paper arguments to be examined separately. Directory inventory 223 entries at this snapshot; no claim of entire-corpus completion.
