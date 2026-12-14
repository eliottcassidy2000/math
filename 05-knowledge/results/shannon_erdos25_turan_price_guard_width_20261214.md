# Erdős #25: the sharp price of a short guard is a Turán density

This extends [the packet width hierarchy](https://github.com/eliottcassidy2000/math/commit/fd8399748aa2f6bffa295fb53ace4ac786de0769) and uses the vocabulary of the [marked divisor-cover atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-marked-overlaps-quantitative-divisor-covers.md). Keep the hierarchy's original physical modulus and varying private-prime extensions. The result prices the pure packet guards forced by every finite-cost bank, not arbitrary covers by measurable sets. It is not the general Erdős #25 density theorem.

In one packet put w_p=1/p, s=Σw_p≤1, δ=max w_p/s. Each k-set T of packet primes must contain a selected nonempty support of size at most r, where 1≤r≤k. Its cost is the product of the w_p. This necessity is from the construction: assigning a fixed T only guards that include individual private primes q costs at least Σ_q 1/(q·∏_(p∈T)p)=∞. Conversely covering T by a pure support protects all of its physical rows.

**Uniformization.** Replace each purchased j-set D, j<r, by all r-sets containing it. These still cover every former k-set, and the cost is at most w(D)s^(r−j)/(r−j)!≤w(D). The same replacement at unchanged fractional weights preserves fractional coverage and never increases cost. Therefore both optima can use only size r.

**Integral price.** Write W_r=Σ_(|D|=r) w(D), and let π be the Turán density of the complete r-uniform hypergraph on k vertices. For r≥2 the optimum C obeys
```
W_r − π s^r/r! ≤ C ≤ (1−π) W_r .
```
The complement of the purchased family is exactly a clique-free r-graph on the packet. Blow vertex p up into a part of size proportional to w_p and put all edges between parts specified by the graph. This remains clique-free: for r≥2 two repeated parts in a clique would give a repeated-part edge; the r=1 optimum follows directly since at most k−1 vertices can remain unbought. Thus for r≥2 the unbought weighted mass is at most πs^r/r!. For the other direction, independently map each packet vertex to a uniform vertex of a finite clique-free template. Keep a packet edge only if its images form a template edge. This stays clique-free and gives expected retained mass W_r multiplied by r! times the template edge count divided by the r-th power of template order. Take large extremal templates, obtaining the upper bound. For r=1 use π=0 and 0≤W_1−C≤(k−1)max w_p instead; the displayed finite bracket is asserted only for r≥2.

Since 0≤s^r/r!−W_r≤binom(r,2) δ s^r/r!, the integral leading constant is (1−π)/r! for diffuse packets (r≥2). At r=2 the constant is 1/[2(k−1)]. This uses the graph Turán theorem, or follows from the weighted proof: if two vertices are nonadjacent, moving all weight onto the one having greater neighbor-weight does not decrease the edge sum. Repeat until the positive support is a clique of size ≤k−1 and apply Cauchy–Schwarz. Balanced multipartite templates attain the constant. At r=1 the leading constant is one.

**Fractional price.** Let F be the fractional optimum and P_k the probability that k i.i.d. draws from weights w_p/s are all distinct. Then
```
P_k s^r/(k)_r ≤ F ≤ W_r/binom(k,r).
```
Every k-set has purchased fractional weight at least one, and a specific r-set is present in the draw with probability at most (k)_r w(D)/s^r. Integrate only over distinct draws for the lower bound; the constant allocation 1/binom(k,r) proves the upper. The leading fractional constant is 1/(k)_r, since 1−P_k≤binom(k,2)δ. Thus the diffuse integral-to-fractional price ratio is (1−π) binom(k,r) for r≥2, and k for r=1. For triples covered by pairs it is 3/2: the asymptotic prices are s²/4 vs s²/6. This quantitative gap survives in legal CRT packets without changing activation. For four-sets covered by triples the coefficient is precisely controlled by the tetrahedron Turán density; this reduction is not a computation of that density. See [Sidorenko's exact definition and examples](https://www.sciencedirect.com/science/article/abs/pii/S0095895624000558).

At r=2,k=3 there is a directly constructive nearly balanced budget: greedily place the next weight on the lighter side of a two-bank split. The imbalance never exceeds max w_p, and purchasing the intra-bank pairs costs s²/4 −Σw_p²/2 + imbalance²/4. Weighted Mantel gives the same expression without the imbalance term as a lower bound. This pins the weighted error to at most (max w_p)²/4, including nondiffuse input.
