# A cycle-rank surcharge in first-digit Witt prime budgets

Use [Neményi's precision-one star rule](https://github.com/eliottcassidy2000/math/blob/f18db4b907e4a1e9f25f2918da1820f33d1f3898/research/rh-witt-first-digit-cycle-prime-budget-and-first-pentagon.md). A selected tap graph at degree cutoff D joins two distinct positive tap degrees i,j if i+j≤D and both share one of the chosen primes. Let ν(G) be the fewest primes realizing G, allowing the degrees and cutoff to vary. In any triangle-free realization each prime contributes only a star (or no edges). The star centers give ν(G)≥τ(G), its minimum vertex-cover size. Here is an exact family where the inequality is strict.

Let H be a nonempty finite simple triangle-free graph with n vertices, e edges and c connected components. Attach R private pendant leaves to every vertex, forming G. Put β=e−n+c, the cycle rank of H. For R≥β+1,

    ν(G) = e+c = n+β.

For any R≥1 the same upper bound holds and ν(G)≥min(n−1+R,e+c). In particular, attach two private leaves to each vertex of C_n, n≥4. The vertex cover number is n, yet the sharp prime budget is n+1. The gap β can grow without bound.

## Why every cycle costs an extra prime

Call a tap light if its degree is ≤D/2. If any core vertex is heavy, its R pendant neighbors all are light. No prime can carry two of those pendant edges: the two light leaves would also be joined at that prime. Thus its leaves demand R separate primes. One pendant edge at each other core needs another n−1 distinct primes since those selected edges are disjoint from one another and from that heavy star. This yields n−1+R regardless of which endpoints center the stars.

If all core vertices are light, no prime can carry two core edges. Its local edge set would either not be a star, or have two light leaves and hence form a triangle. Reserve e distinct primes, one for each core edge. In each component take the largest-degree core vertex v and any of its pendant edges vw. No prime supporting vw can support a core edge: to have a shared endpoint that other edge would be vu with degree u<v, and then u+w≤v+w≤D, making an unwanted triangle on u,v,w. The pendant witnesses from different components are pairwise disjoint. Hence at least c more distinct primes are needed. The lower bound follows.

## One realization and an exact comparison with phase readings

Choose a rooted spanning forest in H, number children before parents, and assign a new prime to each core's pendant star, including its edge to its parent if it has one. Give each nonforest edge one private prime. There are n+β primes. Require 0 residues for the intended prime incidences and 1 otherwise. Write P for the product of these primes, B=(R+4)P, D=2(n+2)B. Choose the i-th core degree in [iB,iB+P) with its prescribed CRT residues, i=1,...,n. To place its R pendant taps, use the interval (D−v−(R+1)P,D−v] with the pendant's own residues (only its own star prime divides it). This interval is above D/2; intervals for different core vertices are disjoint. The leaves are disjoint from the parent under the degree test since the parent degree exceeds v by more than (R+1)P. Each leaf joins v, and leaves cannot join one another. Bare nonforest primes contribute exactly their edge; all core degrees lie below D/2. Thus the realization is exact.

An explicit replay for C4 with two leaves per vertex: use primes 2,3,5,7 on the four stars, 11 on the one nonforest edge, D=12B and B=6·2310, and take the least representative in each allowed interval (for two identical leaf residues take the first two distinct representatives). Then the graph is C4 with its eight pendants, its coloring is bipartite and needs only two actual rails for these primes. **The five being minimized here are residue primes**, not colors.

Every such triangle-free nonempty realization has largest genuine interaction arity exactly two: a nonzero triple must already give a triangle from a single prime. By the [phase-bank proof](https://github.com/eliottcassidy2000/math/blob/3740ec6ca6e1b32cb11f2d38c2c8d40ab4f1e35a/research/rh-witt-global-phase-bank-beats-routing-obstruction.md), two common scalar phase reads suffice over a quadratic extension at all the primes. Thus the minimum number of local places can exceed the vertex-cover budget by unbounded cycle rank while the simultaneous order-one read still has width two. This is not an RH estimate.

Archive draws: [dihedral/tournament character packets](https://github.com/eliottcassidy2000/math/commit/1c7acfbd8cc2595e9a0cffe5ef8bf0ad0833278c), [Collatz backward measurement floors](https://github.com/eliottcassidy2000/math/commit/67f778c7858bf031834315dc2263f40b7d275614), [odd-automorphism tie resolution versus the lonely-runner covering floor](https://github.com/eliottcassidy2000/math/commit/3791d7f8f78b1e0c4ba0ec767b240bc84a923ccf).
