# Odd-order rigidity from the graph of ordinary secants

At the [even-order rigidity boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/5eaf49737052e3c1c9cf04196eb04322da5b9cb0/abstract-concepts/projective-coalition-sharp-rigidity-hyperoval-threshold.md), fractional line multiplicities first appear on a dual hyperoval. In odd order the graph of two-line intersections is necessarily bipartite, which pushes the boundary further.

In a plane of odd order q, write the line packing allowance as (q+1)a+r, 1≤r≤q, and t=q+1−r. At an optimum attaining the pencil upper bound, its nonnegative line slacks have total qt and all pencil sums divisible by q. Put m_0=ceil((4q+6)/3). Then every optimum is a whole-line multiset if

    t < m_0(q+1)/(q+m_0).

This rules out failures below (4/7+o(1))q in every odd plane. For PG(2,p) of odd prime order, the same method with the dual code strengthens the necessary condition for failure to t≥ceil(2(p+1)/3).

## Build a graph on the nonzero residual lines

Let there be m bad lines, with residues s_L in {1,…,q−1}. At each point of a bad line of residue s, the other slacks sum to at least q−s. Summing over its q+1 points and including its own slack yields qt≥q(q+1−s). Thus s≥q+1−t, and

    m(q+1−t) ≤ qt.

Through each point of a bad line there must be another bad line, since the pencil residue vanishes. Join two bad lines when they meet at a point incident to exactly two bad lines. Along any such edge their residues add to q. An odd cycle would force its starting residue to equal q/2, impossible for odd q. Hence the graph is bipartite.

Fix one bad line. Its q+1 points distribute the other m−1 bad lines into groups, each nonempty. Each group other than a singleton consumes at least one of the (m−1)−(q+1) excess lines; singleton groups are precisely graph neighbors. Its degree is therefore at least 2q+3−m. A bipartite graph on m vertices has minimum degree at most floor(m/2), including the case of an isolated vertex. It follows that m≥m_0. Combining this with the slack bound gives the claim. For example q=7 remains rigid at t=5, the first integer not covered by the even-boundary argument.

For prime p the residual vector on lines is a codeword of the dual p-ary incidence code of the dual Desarguesian plane. Its support is at least 2p by the classical minimum-distance theorem (see [Key and collaborators, Result 3](https://www.math.clemson.edu/~keyj/Key/KMM4RFinal.pdf#page=5)). Substituting m≥2p in the same slack bound gives the stronger prime-order conclusion.

## A witness at t=q with enough baseline

To bracket the transition, take two different points P and Q. Give slack c to each of the q lines through P except PQ, and q−c to each of the q lines through Q except PQ, with 1≤c<q. Away from PQ each point sees exactly q slack. On P and Q it sees qc and q(q−c), respectively; every other point on PQ sees zero. Thus the pencils are divisible by q and the total slack is q², i.e. t=q. Choose c nearest q/2. The weights a+1 minus the pencil slack divided by q are nonnegative once a≥ceil(q/2)−1. The incidence identity recovers these specified line slacks, so this is an attaining non-line-multiset solution.

The lower bounds are uniform over the baseline and are not claimed sharp for odd q. The upper witness requires the displayed baseline. The gap between them is a weighted code problem: the support of a residual word matters, but so does the sum of its least positive representatives.
