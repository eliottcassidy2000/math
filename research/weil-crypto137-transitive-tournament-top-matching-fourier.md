# Exact Fourier degree and top matching support of tournament transitivity (directory 137)

Inspired by the [source overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000137-collisions-unlikely-np-hard/README.md)'s distinction between fixed resources and adaptive queries. We study a finite Boolean tournament predicate only; no hash-collision reduction or complexity-hierarchy collapse is asserted.

Let n≥2, N=binom(n,2), x_ij∈{±1} the orientation of each named arc relative to increasing label order. T(x)=1 for transitive tournaments, zero otherwise. Under uniform orientations use the Fourier coefficients T̂(K)=2^(−N)Σ_x T(x)∏_{e∈K}x_e. Put r=floor(n/2).

**Theorem 1.** The exact real multilinear polynomial degree of T is N−r. Its highest-degree Fourier support consists precisely of complements of maximum matchings of K_n. Every such coefficient has magnitude 2^r r! / 2^N; there are n!/(2^r r!) of them, so their total squared Fourier mass is n! 2^r r! /4^N.

**Proof.** Transitive orientations are in bijection with total orders σ of the names. For an omitted undirected edge graph H=K_n\K, the full product of arc signs is sign(σ), taking orientation of increasing labels as positive. Hence
              2^N T̂(K)=Σ_σ sign(σ)∏_{e∈H}x_e(σ).           (1)
If H has two isolated labels, swapping those labels reverses sign(σ) but leaves every H comparison unchanged. Thus coefficients with fewer than r omitted edges vanish: at least two labels are isolated.

There is a second cancellation rule. Partition H into its connected components. For a fixed internal order in every component, sum over their interleavings. In a shuffle word, pair consecutive positions (1,2),(3,4),...; at the first pair of positions belonging to different components, swap them. This reverses the global permutation sign without altering any internal order, and defines a fixed-point-free involution. The surviving shuffles each have constant component label on every pair. Consequently there are no survivors if more than one component has odd size. If the component sizes s_1,...,s_c have at most one odd entry, all surviving shuffles have positive sign relative to concatenating the components in a fixed order (moving entire two-position blocks has even sign, including moving the lone singleton past such blocks). The number is the multinomial (floor(n/2);floor(s_1/2),...,floor(s_c/2)).

More generally (1) therefore factors into this signed-shuffle multiplier times the product of the internal component sums of the same form (and a fixed sign from regrouping the original labels). It vanishes if two odd components occur even when neither is isolated.

If |H|=r, the only way to cover ≥n−1 vertices is a maximum matching, except for even n where one 3-vertex path, one isolated vertex, and r−2 disjoint edges could occur. The latter has two odd components and cancels. In the matching case survivors of the involution order r named pairs and, if n is odd, put the isolated name last. Each pair contributes two choices of internal orientation; reversing a pair changes both the permutation sign and its H comparison, so its contribution is unchanged. All surviving terms thus have the same sign. There are exactly 2^r r! survivors, proving the value, degree and support. Counting maximum matchings and multiplying by the squared magnitude gives the mass formula.

## Exact positive certificates and distinction from adaptive depth

A partial arc assignment is a positive certificate when every completion is transitive. In any one transitive completion, every unspecified arc must join consecutive labels in its total order: reversing an arc spanning an intermediate vertex would give a directed triangle. The unspecified edges must also be disjoint, since if a total order has two consecutive free edges sharing a vertex, reversing both with the third fixed creates a triangle. Conversely, a matching of adjacent pairs can be independently swapped, and every completion remains transitive.

Thus the largest all-positive cube has dimension r, exactly matching the Fourier-degree deficit. For a general omission count j≤r the number of distinct j-dimensional positive faces is
                  n! binom(n−j,j) / 2^j.
Choose the order and a matching of j adjacent positions; each face is counted 2^j times, since exactly those pair swaps preserve it. In particular the minimum positive certificate cost is N−r. For deterministic query trees this and the real degree both give the lower bound N−r; neither proves that an unknown order can always be certified with that many queries.

Indeed exhaustive decision-tree recurrence D(P)=0 for a monochromatic subcube, otherwise 1+min over unread edges of max(D(P with edge ±)), gives n=3,4,5 exact depths 3,5,9 respectively versus degrees 2,4,8. The three small cases all have a one-query adaptive premium. No extrapolation to n≥6 is claimed.

A nonadaptive fixed query set must contain every edge: if edge {u,v} is unqueried, take a transitive order with some name between u and v, then reverse that arc only. For n≥3 this produces different answers with identical queries. Hence fixed exact depth is N.

Independent check: full Walsh transform for n=2,...,6, 33,866 coefficients in total; top support counts 1,3,3,15,15 and unnormalized magnitudes 2,2,8,8,48. Exact integer arithmetic throughout. The n=3,4,5 optimal-depth recurrences visited 13,477,28,831 nonterminal subcubes.

## Structural crosswalk

* [Tailored truthful apex certificate](https://github.com/eliottcassidy2000/math/blob/9a4706ca017d6a714bb756ddd2f0a72221071ce4/05-knowledge/results/tournament_shortest_sparse_truthful_apex_certificate_20261210.md): the consecutive singleton runs contribute floor(L/2) in an apex certificate. Here the same adjacent-pair matching is the exact free-face dimension of the whole transitive predicate; an apex contact and a free arc are distinct resources.
* [Four-vertex two-arc rainbow and even-path Fourier clock](https://github.com/eliottcassidy2000/math/blob/9a4706ca017d6a714bb756ddd2f0a72221071ce4/research/tournament-two-arc-rainbow-and-even-path-fourier-clock.md): opposite free arcs allow either a uniform transitive face or rainbow isomorphism diversity depending on the fixed intershore block. The Fourier theorem detects precisely opposite-arc complements at n=4, not individual face outcomes.
* [Mersenne circular trade winding metric](https://github.com/eliottcassidy2000/math/blob/9a4706ca017d6a714bb756ddd2f0a72221071ce4/research/tournament-mersenne-circular-trade-weighted-winding-metric.md): adjacent swaps change one named comparison. Our sign-reversing shuffle swaps are the zero-winding linear mechanism, while circular winding requires extra integer data.
* Peer [sharp Condorcet-winner-or-none query budget](https://github.com/eliottcassidy2000/math/commit/0e81cb6ed20c523b853c56476000960b9d9a4c86): positive star versus negative functional graph determines a different predicate. The current maximum adjacent-pair freedom is the corresponding positive-certification resource for total transitivity, and its Fourier degree is exact. Neither implies PH noncollapse or a general polynomial decision-tree equality.

