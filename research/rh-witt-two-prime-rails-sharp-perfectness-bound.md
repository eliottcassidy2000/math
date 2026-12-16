# Two-prime Witt rails: no gluing tax at precision one, and exactly one possible extra color otherwise

[Littlewood's three-prime pentagon](https://github.com/eliottcassidy2000/math/blob/604e440293c39848ea2d3c8d8464f03d27221b39/research/littlewood-rh-witt-rail-local-global-chromatic-obstruction.md) shows why CRT does not force one common geometry. Here is a sharp boundary for **two** distinct primes p,q and any selected tap bank. A global edge means a conflict at either prime, under the same degree cutoff D.

1. At precision one at both primes, the common rail count is exactly the larger local rail count. There is an explicit common optimum coloring for every tap bank.
2. At any two precisions the common conflict graph satisfies χ≤ω+1, on every induced subgraph. The extra color really occurs: for **every ordered pair** of distinct primes, precisions (2,1) admit an induced pentagon using just five taps.

## Minimum precision: a common coloring, not just absence of a pentagon

At precision one, local conflicts at r require both taps to be divisible by r and their degree sum to be at most D. Taps supported at neither prime can be omitted. Split into small taps i≤D/2 and large taps i>D/2. Large taps are pairwise nonadjacent. Among the small taps, let A denote p-only, B denote q-only, and S denote both. The sets A∪S and B∪S are cliques, with no cross-edges between A and B. Give each member of S a private color, then assign A and B the same ordered palette in increasing tap degree within each set, starting at its first slot in both cases. This uses m=|S|+max(|A|,|B|) colors.

A large tap j sees only an initial degree prefix i≤D−j among small taps. If it is p-only, its neighborhood consists of S and A in that prefix, and is a clique. The q-only case uses S and B. If supported at both primes, it sees all three sets in the prefix. Because A and B used the same ranked palette, the number of colors used in this neighborhood is exactly the maximum size of an S∪A or S∪B prefix clique. In any case, if it sees all m colors, it extends a monochromatic-prime local m-clique to m+1. Otherwise assign any unused color. Large taps do not conflict with one another, so if needed they all share the same extra color. The maximum local clique size (hence local rail count by the [single-prime coloring](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md), or the same one-prime proof above on a selected bank) is therefore exactly the common optimum. This excludes all two-prime gluing overhead at these precisions, not only the first odd-cycle example.

## Arbitrary precisions: one extra color is an absolute upper bound

On the small half every degree sum is at most D. The two local graphs there are valuation-threshold graphs. The complement of their union is an intersection of two threshold graphs; it is perfect by the [two-threshold theorem](https://github.com/eliottcassidy2000/math/blob/6e53db5d9e95566a7a1acb5593bec7a85eefe40d/research/rh-witt-carry-conflict-graph-perfect-and-exact-rails.md). By the same perfect graph criterion (no odd hole or antihole) the union is perfect. Color the small half with its clique number. The large half is still independent and uses at most one extra color. The proof works on every induced subgraph. It does not assert that the union clique number equals the largest local clique number outside precision one.

## A uniform two-prime pentagon as soon as one precision is raised

Put m=max(p,q), let A=p² ceil(m/p²), and D=p²q+m. Work modulo p² and modulo q. The five taps in cyclic order are

    p, A, pq, q, p²q.

The integer A is strictly greater than m and not divisible by q. It is p² if q<p, while if q>p the integer multiplier ceil(q/p²) is strictly between zero and q. Also A+pq ≤ m+p²+pq ≤ m+p²q=D for distinct primes. Thus under precision two at p the surviving edges are p—A, A—pq, and p—p²q. The p-only chord A—p²q fails the degree test, and pq—p²q fails it as well. Under precision one at q the surviving edges are pq—q and q—p²q; the third candidate pq—p²q is still too long. Neither p nor A is divisible by q. These are precisely the edges of the displayed pentagon; each local graph has two colors but the common graph needs three. For p=2,q=3 this is (2,4,6,3,12) at cutoff 15.

In the actual rail geometry, this says one more p-adic digit can change the answer to the gluing question, not just the multiplicity on an already forbidden pair. This remains a finite common-coloring statement, not a theorem about the absolute tensor or its height.
