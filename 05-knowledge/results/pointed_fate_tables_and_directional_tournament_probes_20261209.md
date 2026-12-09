# Pointed fate tables: preserve the object while changing the question

**Status:** exact rank of a finite-horizon Collatz fate table at large seed heights, and the exact null space of an all-cuts tournament response. These are proof-design constraints, not solutions of Collatz or Chan–Pak.

In a tournament every unordered pair has a comparison, but a scalar summary is still not “every perspective.” A pointed proof keeps an object x and labels every probe c, then studies R(x,c). If two rows match, they are interchangeable only for that declared family of probes. To infer a fate under further operations one needs the family closed under those continuations, or a proof that its discarded information is irrelevant. This adds a concrete pair of tests to the [relational circuit moment](relational_circuit_reciprocity_6_12_24_20261209.md), [phase-sensitive tensor barrier](collatz_tensor_resolution_and_height_budget_20261209.md), and [continuation map](research_continuation_map_20261208.md).

## 1. The exact rank of jointly observing first descent from all horizons

Use the shortcut Collatz map. Let τ(n) be the first t≥1 with T^t(n)<n (∞ if absent). For horizon L≥1 form the labelled matrix

    R_L(n,t) = 1_(τ(n)>t),   0≤t≤L.

Take rows from any contiguous interval of 2^L integers with least seed at least 3^L. Then its real rank is exactly

    floor(L/log_2 3)+2.

Proof: an initial parity word of length L specifies one residue modulo 2^L, so the interval supplies every word (the [parity coding](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)). At prefix j the affine formula is (3^s n+B)/2^j with 0≤B≤3^j−2^j (replace every even letter by an odd one to maximize the carry). Above the stated seed height, a contracting coefficient always pays this carry, since the positive integer gap 2^j−3^s is at least one. Expanding coefficients never give descent. Thus the row's true stop through L agrees with its coefficient stop.

At the first downward crossing j, the last step is even, so the coefficient just before and at j has the same exponent s of 3. Necessarily j−1≤s log_2 3<j. Conversely every possible j=floor(s log_2 3)+1, with s≥0, is achieved by starting with s ones followed by zeros: all earlier coefficients are ≥1 and this is the first strict drop. There are floor(L/log_2 3)+1 such stopping times up to L. Include also the row surviving all L steps, visible for instance on the all-one word. The distinct rows are stepped indicators, and they are linearly independent: subtract two successive rows or take their triangular minor at the change columns.

Consequently no fixed-dimensional **linear** readout with a common readout vector for each horizon can recover the exact fate table for all L. The lower bound is linear in L. It allows arbitrary encoders of the seeds into that feature space and does not assume a particular tensorization. On the other hand, if the actual clipped stopping time is already known, a scalar comparisons test suffices: the sign matrix has sign-rank two from τ−t−1/2. Indeed different rows cannot be represented by a rank-one sign factor because the t=0 column is all positive. The sharp distinction is between representing an answer and deriving it; this rank theorem is not a complexity lower bound for arbitrary nonlinear algorithms. A survivor row visible at one finite horizon is also shared by arbitrarily long finite stops, so treating that row as a discovered infinite trajectory would reintroduce the original quantifier error.

## 2. All ordinary one-apex probes still hide a directed cycle current

For an ordinary tournament T with labelled vertices, let W_ij be the total for even-vertex i-to-j directed simple paths in the core, each weighted by H of the complement of its vertices. An ordinary new apex v beats S and loses to its complement. By [odd-cycle packing](https://arxiv.org/abs/2307.05569) (or the [overlap recurrence](chanpak_overlap_transfer_two_switch_20261209.md)) its path count is

    H(T+v_S) = H(T) + 2 q(S),
    q(S)=sum_(i in S, j outside S) W_ij.

Here the designated apex is held fixed while every possible incidence perspective is tried. The full cut deck q(S) determines exactly the row sums r_i and the symmetric pair weights:
     
    r_i=q({i}),
    W_ij+W_ji = q({i})+q({j})−q({i,j}).

Conversely these reconstruct every cut: q(S)=sum_(i in S) r_i − sum_({i,j} contained in S) (W_ij+W_ji). The kernel in the vector space of real directed weights with zero diagonal is therefore exactly the skew-symmetric zero-row-sum space, of dimension binom(n−1,2). This is true *despite* observing every cut. Equivalently the missing variables are triangular circulations rooted at a fixed vertex; if two weights have the same deck and those rooted circulations match, their difference is skew and has all triangle sums zero, hence is a potential gradient. Its zero divergence then makes it zero. Rooted triangle values are a minimal additional set of independent linear probes in that linear model. It is not asserted that arbitrary weight matrices occur as tournament W.

The loss occurs on real tournaments: a labelled directed triangle and its converse have W equal to their respective adjacency matrices. All the apex counts are equal across these two cores (3 when S is empty or full and 5 for all other S), although their triangle currents point oppositely.

## 3. A changed probe, not more copies of the same probe

One can separate that exact collision by allowing independent in/out contacts and therefore using the binary-digraph extension rather than pretending an ordinary tournament does it. As in the [one-apex defect formula](odd_binary_matrix_defect_polygon_20261130/README.md), let a describe outgoing apex contacts, b incoming, and count

    F(a,b)=u·a+v·b+b^T M a.

Here M_ij counts ordered covers of the core by two nonempty paths, the first ending at i and the second starting at j. With both contact slots independently choosable, the mixed difference

    F(e_j,e_i)−F(e_j,0)−F(0,e_i)+F(0,0)=M_ij

recovers a directed, endpoint-marked response. For C_3, if i→j in its cyclic order, both ways of assigning the third vertex to the prefix or suffix are legal and M_ij=2; for its converse both fail and M_ij=0. The actual H of this particular independently guarded binary board is 4 versus 2. This separates a pair that all ordinary apex orientations miss. This is a response on the larger binary-matrix class, not an arithmetic switch on ordinary tournament counts.

The proof-design takeaway is concrete: index one side by objects or starts, the other by **labelled legal questions**, and derive which distinctions their whole table retains. When it forgets a current, change the kind of question; when its rank grows with the horizon, either keep that growing information or prove an argument that controls it without computing every row. For universal Collatz the missing terminal certificate is still an arithmetic height bound on one fixed address; for a predetermined seed, an actual finite route below it is sufficient. The observer calculations do not fill that gap.
