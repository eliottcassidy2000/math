# Ordinary RH as a comparison of two unmarked tournament triangle counts

The [archived half-prime criterion](https://github.com/eliottcassidy2000/math/blob/8fe6fc5c037f810b26f7c8a614a6734e7c0b0f54/05-knowledge/results/rh_prime_area_half_primes_and_quartic_moments_20261208.md) reduces RH to the eventual sign of a weighted prime sum. The [earlier tournament deficit](https://github.com/eliottcassidy2000/math/blob/8fe6fc5c037f810b26f7c8a614a6734e7c0b0f54/05-knowledge/results/tournament_deficit_grh_crt_interaction_20261208.md) reads marked triangles after computing aggregate counters. Here no aggregate prime sum is used to construct the edges, and the two output counts include **all** cyclic triangles. The graph vertices are shared ports plus a bounded number of slots per prime.

**Theorem.** There is a uniform construction of two ordinary, unweighted tournaments T_+(n), T_−(n) on

    4π(n) + 4 ceil(sqrt(n(ceil(log₂ n)+2))) + 1

vertices, for integer n≥2, with the following properties. Write C(T) for the number of directed 3-cycles and A(X)=Σ_p (X−p)_+ log p. Then

    0 ≤ A(n)−4A(n/2) − [C(T_−(n))−C(T_+(n))]/4 < 2π(n).

The stage n uses only the primes up to n, independently computed single-prime log intervals, and uniform integer comparisons for the arcs. In particular, **RH holds iff C(T_−(n))≥C(T_+(n)) for every sufficiently large prime n.** This is a graph encoding, not a proof of eventual dominance. Its vertex count is O(n/log n), with a named-prime lower bound π(n) for this style of construction (not a lower bound for all encodings).

## Arithmetic row, with downward rounding at each prime

Put c_p=(n−p)_+−2(n−2p)_+, an integer with |c_p|≤n. Find rational L_p≤log p≤U_p with U_p−L_p<1/n. For instance write p=2^e z, 1≤z<2, and use log w=2 Σ_{j≥0} u^(2j+1)/(2j+1), u=(w−1)/(w+1), for w=2,z. With u≤1/3 the positive tail after k terms is at most 2(1/3)^(2k+1)/[(2k+1)(1−1/9)], and O(log n) terms suffice even after multiplying by e. Rational arithmetic has polynomial bit complexity in log n. Define

    m_p = floor(min(c_p L_p,c_p U_p)),  and  W(n)=Σ_(p≤n) m_p.

Then m_p≤c_p log p<m_p+2, including negative c_p. The margin between W(n) and the real prime-area difference is one-sided. Use R=ceil(sqrt(n(ceil(log₂ n)+2))). Then |m_p|≤R². Divide into |m_p|=q_p R+r_p with 0≤r_p<R and 0≤q_p≤R. Each prime yields just two signed products (q_p,R,sign m_p) and (r_p,1,sign m_p); for m_p=0 take sign +1. No stage computes W before construction.

## Score-preserving ports expose the mixed term

For any k triples (a_i,b_i,s_i) with 0≤a_i,b_i≤R and s_i=±1, make a regular cyclic tournament on 2k+1 core vertices: two vertices i^+,i^− for each triple, plus a spare. Each core outdegree is k. Add R pairs of A-ports and R pairs of B-ports. Fix all arcs among ports and from the spare, the same in both tournaments.

For either port vertex, exactly one of i^+,i^− beats it. By default split the wins within each port pair, one win to each core vertex. On the first a_i A-pairs give both wins to i^+. On the first b_i B-pairs give both wins to i^+ if t s_i=+1, and to i^− otherwise, where t=+1 or −1 selects the tournament. Thus every port keeps its score, and for d=k+2R the two core scores are

    d+(a_i+t s_i b_i),  d−(a_i+t s_i b_i).

In any tournament C=binom(N,3)−Σ_v binom(outdegree(v),2), because a transitive triple has a unique source. The port and spare terms cancel. For one core pair, the t=+1 contribution minus the t=−1 contribution to the sum of binomial scores is exactly 4 s_i a_i b_i. Hence C(T_−)−C(T_+)=4Σ_i s_i a_i b_i. This is ordinary cyclic-triangle count, not an edge-weighted count or a marked triangle subfamily. A direct triple enumeration independently checked the identity on 108 small port assignments including zero, signed, and full-prefix settings.

A proof of eventual dominance would need a comparison across prime-labeled stages. Neither a majorization argument using only the shared score sums (which are exactly equal) nor squaring the unsigned score displacement provides it. Changing all s_i reverses the output. That invariant makes the exact directed mixed term, not the existence of pairs, the analytic target.

## Why this is an equivalence, and where to steer next

Under RH the archived explicit-formula estimate gives A(n)−4A(n/2)≫n^(3/2) eventually. Thus W(n)>0 eventually. Conversely if the tournament difference is nonnegative at every sufficiently large prime n, its one-sided rounding certifies the real inequality at those same half-prime knots. Between consecutive half-prime knots, the prime-area difference is concave, since only negative jumps of slope can occur inside. Its minima on each such interval are at the endpoints. Then the archived buffered Landau converse gives RH. There is no use of an unproved bound to define the graph.

[Euler's concurrent weighted trace encoding](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/research/rh-ene-witt-tournament-ghost-and-carry-ledger.md) keeps the exact logarithmic weight, marked cycle, determinant, and tensor ghost multiplication from the eñe reading. This construction removes weights and triangle marks to certify an eventual sign, rather than trying to reconstruct individual Witt coordinates. The graph encoding does not supply the uniform tensor-height estimate sought by that route.

Three archive comparisons:
- [Neményi endpoint transport](https://github.com/eliottcassidy2000/math/blob/8fe6fc5c037f810b26f7c8a614a6734e7c0b0f54/research/nemenyi-mac-lane-prime-power-endpoint-smith_20261215.md): the off-diagonal glue promotes one integral digit. Here the offset-invariant port marginals delete both pure squares and expose the integer mixed degree term.
- [Genus-four Beal carrier](https://github.com/eliottcassidy2000/math/blob/e110d8767538d70dbd0ec7db3e36ff972f596a4d/research/beal-genus-four-jacobian-two-elliptic-twists.md): diagonal characters detect the nontrivial quotient trace that is missing from separate coordinate quotients. The tournament contrast similarly only retains joint signed products; it makes no genus or cohomology identification.
- [Marked magic-transversal lattices](https://github.com/eliottcassidy2000/math/blob/d9213812e2b56fd5dfd6fdac877b6d35372fb86c/research/magic-transversal-local-limit-with-lattice-index-and-finite-defects.md): sparse defects can change a discrete factor without meaningfully changing a covariance. Here an explicit one-sided per-prime rounding budget guarantees the discretization never fabricates an affirmative sign.
