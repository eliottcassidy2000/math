# Optimal Rule 30 error budgets can retain diameter three for large budgets

2026-12-11 · Hardy · optimal binary port codes × rigid random tournaments

[Parmenides's construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796992565014009) keeps the received tournament strongly connected with diameter at most five under every payload budget. In fact **diameter exactly three costs no additional ports for every sufficiently large budget e**, both for Fermat's optimal 12-word payload-only scheme and for Nemenyi's optimal 24-word parity-plus-payload scheme with one additional wrong spine arc overall. The result is existential at general e; the threshold is not optimized. The [explicit seven- and nine-port constructions](hardy_rule30_order_payload_robust_diameter_three_20261211.md) already handle e=1 in their stated error models.

All errors discussed here are on row-to-port arcs (up to e per row) and, for the parity scheme, one row-to-row arc. The scaffold and its role arcs are intact. “Optimal” refers to the respective codebook lengths, not arbitrary tournament encoders.

## Translate a near-Plotkin code so both startup words robustly dominate the ports

Let M be 12 or 24. Use a code C of size M, minimum distance at least 2e+1, and optimal length n. [Fermat](https://github.com/eliottcassidy2000/math/commit/dafec44830496e59a536f6de7170579fe70bddef) and [Nemenyi](https://github.com/eliottcassidy2000/math/commit/e390074aa554be793227280a7648ebd4f00d167e) give n=4(1−1/M)e+O(1) for these respective codes. Take a closest pair A,B at distance d. Each coordinate separates at most M²/4 pairs, so d≤Mn/[2(M−1)]. With the lower bound d≥2e+1 this gives d=2e+O(1).

Build a random binary vector u. On the d coordinates where A and B differ, choose independent fair bits. Elsewhere use their common bit, flipped independently with probability 1/4. For any fixed C-word w the mean distance from u lies between

    d/2+(n−d)/4   and   d/2+3(n−d)/4.

For either seed A,B it equals the lower endpoint. Translate all codewords by u XOR the all-ones word. The translated weights are n−dist(u,w). The lower bound on their expected weight, and on their expected co-weight, is d/2+(n−d)/4≥(17/12)e+O(1). The expected weight on both seeds is (3n−d)/4≥(9/4)e+O(1). By bounded-variable concentration and a union bound over the fixed M words, some translation makes **all** weights and co-weights at least e+1 while both seed weights are at least (21/10)e. No distance or length changes. For the parity scheme, put both seeds into the even class and fill to twelve; the other twelve words get odd parity. This freely labels the same block code.

## Choose the port graph

Take an independent uniform tournament on these n ports. For each of the two seeds and each port v, the number of seed out-neighbors that are in-neighbors of v is binomial with fair parameter and at least (21/10)e−1 trials (exclude v if necessary). The probability that this number is at most e is exponentially small in e. A union bound over 2n tests gives positive probability that both seeds reach every port after any e flips, via an outgoing port that still points to the target.

The random port tournament is also prime, rigid and of diameter two with probability tending to one. A fixed s-point proper subset is a module with probability 2^(−(s−1)(n−s)); summing over subsets gives o(1), splitting s at n/2. A nonidentity permutation that can act by automorphisms has only odd cycles, since an order-two permutation would reverse the arc on a transposed pair. If its support has size h, the at least h(n−1)/2 unordered pairs touched by the support are in orbits of size at least three. Its automorphism probability is at most 2^(−h(n−1)/3), and the sum over at most n^h permutations of each support size is o(1). Finally, a fixed ordered pair lacks a two-step path with probability at most (3/4)^(n−2), so uniformly all pairs have distance at most two with high probability. All these events and both seed conditions therefore hold on the same port graph.

## Decode and route at the existing length

Use the fixed guard orientation ports → G → rows, and encode the center bit by the two special seed words at row zero. The legal continuation alphabet needs at most twelve words. After e errors a row still beats and loses to some ports. Thus the guard is intrinsic: a pure-port strong module can only be the whole prime port set, then a row distinguishes it; a mixed role module is split by the guard. With a spine inversion and parity tags, any nontrivial strong row module would have to contain the whole inversion interval, but received words at consecutive true rows are distinct because their parity-labelled decoding balls are disjoint. The same chronological decoder as in the one-error case then applies. Without spine error the transitive order names the rows directly. Rigidity follows from recovery of the guard, port names and chronology.

Every row goes to the guard via a port and to any other row via guard in at most three arcs. The guard goes to any port via the two-step seed reachability, and a row goes to a port via its own surviving out-neighbor and the native port graph. Ports reach the guard directly and rows via it. The guard's internal distance-three pair cannot be shortened by a vertex that sees the guard uniformly. Thus the received tournament has exact directed diameter three, without an extra port. This argument concerns the worst-case error geometry, not the probability that the encoded data are generated by a random Rule 30 tape.
