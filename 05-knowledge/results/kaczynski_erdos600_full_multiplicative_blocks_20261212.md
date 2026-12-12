# Erdős #600: full multiplicative blocks and a same-order obstruction

Let F_k(n) maximize the edge count of a triangle-supported n-vertex graph with edge book sizes at most k. Thus e(n,k+1)=F_k(n)+1 for the [Erdős threshold](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). The two conclusions below concern consecutive caps one and two. They do not prove the all-orders limit or the ratio-one question.

## Positive gain in exact-size random doubling

Take a cap-one extremizer on n vertices. For n<N≤2n set d=N−n, double a uniformly random d-set of vertices into independent twins, and replace each original edge by its complete bipartite lift. The triangle on an original edge is unique; every lifted edge is in one or two triangles, according to whether its original third vertex was doubled. Hence

    F_2(N) ≥ F_1(n) [1+2d/n+d(d−1)/(n(n−1))].

The last positive term is the probability that both ends are doubled; it must not be dropped. Put f(n)=F_1(n)/n² and g(N)=[F_2(N)−F_1(N)]/F_1(N). Direct normalization gives

    (1+g(N)) f(N) ≥ [1−d(n−d)/((n−1)N²)] f(n).

The loss is at most d/n² for n≥2, and for N≤2n this is at most 2(1/n−1/N). Thus losses are summable along **every** unbounded increasing chain with all rates N/n≤2. If Σg(N) were finite along such a chain, iterating would give a positive lower bound for f, contradicting the Ruzsa–Szemerédi triangle-removal conclusion f(n)→0. This is a chain statement; it does not exclude an arbitrarily sparse sequence of exceptional orders.

**Block consequence.** For every 1<λ<2 and ε>0, there are arbitrarily large starting orders N such that at each integer n∈[N,λN],

    e(n,3)/e(n,2) − 1 ≥ 1/[log n (log log n)^(1+ε)].

Otherwise every sufficiently late interval has a bad order. Starting from one, repeatedly choose the next bad order in [ceil((1+δ)n),λ ceil((1+δ)n)], where δ>0 and λ(1+δ)<2. This yields a chain with ratios at most 2 and n_i growing geometrically. The displayed envelope is summable on that chain, and g(n) is at most twice the relative threshold gap once F_1(n)≥1. Contradiction. Combining these blocks with the standard Behrend lower construction F_1(n)≥ n² exp(−c√log n) gives full multiplicative blocks of nearly quadratic absolute gaps. Those lower bounds do not persist for all n by this argument alone.

## A same-order matching certificate for general k

For any cap-k extremizer G, let Q be its nonedges with codegree in {1,…,k+1}, and choose a matching M in Q. For each proposed insertion xy, mark the two old triangle sides through each of its codegree witnesses. Two insertions conflict only if an old edge is marked twice; any conflicting insertion then has an endpoint among the at most k+1 common neighbors of x,y. Since M is a matching, the conflict graph has maximum degree at most k+1. Greedy coloring finds at least ceil(|M|/(k+2)) pairwise nonconflicting insertions. No new triangle contains two inserted edges because they are disjoint, so every old edge gains at most one triangle, and each new edge has its original codegree. Therefore

    F_(k+1)(n) − F_k(n) ≥ ceil(ν(Q)/(k+2)).

In particular a bounded consecutive-cap gap forces all such nonedges in every extremizer to meet a set of at most 2(k+2) times the gap vertices (take endpoints of a maximum matching). This is a concrete same-order test. It is not a consequence for all cap-one graphs: for example KG(6,2) has edge codegree one and nonedge codegree three; its categorical powers still give no low-codegree nonedges of the requisite kind. The remaining target is to exploit *extremality* to force a growing Q-matching, or find another source of same-order repairs when Q is empty.

## One-sixth gain at the same order in an explicit near-quadratic family

This complements [Hadamard's concurrent matching certificate](https://github.com/eliottcassidy2000/math/commit/6071fd34e52f9cb722a069a6b2785331284ab8c1), whose structural obstruction also distinguishes individually safe insertions from simultaneous ones.

Start with a three-term-progression-free set S of nonnegative integers. Set S'=3S+{0,1}. It is still progression-free: in an equality d_1+d_2=2d_3 the low-digit difference lies between −2 and 2 and is divisible by 3, so all low digits agree and the high digits make an original progression. On three equal parts indexed by Z/N, put edges A_x B_(x+d), B_y C_(y+d), and A_x C_(x+2d) for each d∈S'. Take N>12 max S' to avoid every wrap in the displacement equalities. An original triangle forces d_1+d_2=2d_3 and is therefore the unique page of its edges.

Insert every absent A_x C_(x+6s+1) for s∈S. The target displacement has exactly two ordered decompositions into steps in S': reducing the step sum modulo 3 forces opposite low digits, and the high digits form a progression centered at s, hence both equal s. Thus they are (3s,3s+1) and its reverse. Each inserted A–C edge has exactly two pages; every old A–B or B–C edge is used in exactly one added page (the required opposite low tag); old A–C edges keep their one page. There are no triangles with two new edges by tripartiteness.

There are N|S| insertions on the identical 3N vertices, against the original 6N|S| edges. With usual Behrend choices for S the host is near-quadratic. This proves same-order one-sixth gain for the marked family, not that the global extremizer has such a clean pair of tag choices.
