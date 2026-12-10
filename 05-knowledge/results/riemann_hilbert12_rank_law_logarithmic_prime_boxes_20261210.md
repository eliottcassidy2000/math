# The rare rank probabilities need only logarithmically many arc tests

The [colored-tournament rank law](https://github.com/eliottcassidy2000/math/commit/84f1b4ed3ee0742494267e02701549c67e4a34f7) for r distinct primes 3 mod 4 up to X remains valid, including **relative asymptotics for both exceptional rank probabilities**, throughout

    3 ≤ r ≤ (1/4−δ) log₂ X

for every fixed δ∈(0,1/4). This extends the square-root-of-logarithm range available for the full tournament distribution. The rank sees only certain one-star and two-star cylinders, not every arc of the tournament.

Write q=2^(1−r), t=(r−1)2^(2−r), and B=binom(r,2)−r. The rank probabilities for B−1, B and B+1 are asymptotic to 1−(r+1)q, (r+1)q−r q²(1+t), and r q²(1+t), respectively. The zero case at r=3 is exact.

## Few prescribed arcs

The law is R=B+s−d, where s is the sink bit and d says some out-neighborhood sees both mod-8 colors. To evaluate the probabilities only S={s=1}, T={d=0}, and S∩T are required.

For fixed colors, a specified sink prescribes r−1 arcs, and different sink choices are disjoint. If the colors are all equal, T holds identically. If each color occurs twice, T is impossible. In a singleton-color vector with exceptional vertex b, T is the following disjoint union:
- b beats everyone (r−1 specified arcs);
- for some c≠b, b beats everyone except c, and c is the sink of the other-color subtournament (2r−3 specified arcs).

In the first branch, S holds if some c≠b is the sink of the other-color subtournament, a disjoint choice which adds r−2 constraints. In the second branch S cannot hold. Thus every nontrivial term is a cylinder with at most 2r−3 specified arcs. This also gives the joint probability formula without having to know the distribution of induced tournaments on the other vertices.

## Relative control for a cylinder

Condition on any prescribed mod-8 vector and take k prescribed arcs. The quadratic large sieve bound from the earlier note applies uniformly to **each** nonempty edge-product moment, irrespective of how many other edges are present in that product. It remains O_ε(X^(−1/2+ε)) for r=O(log X): freezing all but two variables and excluding repetitions costs only the ratio between a product of prime counts and the number of distinct tuples, which is 1+O(r² log X/X).

Expanding a k-arc cylinder therefore gives probability

    2^(−k) [1+O_ε(2^k X^(−1/2+ε))].

Since k≤2r−3, the relative error tends to zero uniformly in the stated range (choose ε<2δ). Finite or growing disjoint sums of cylinders inherit that same relative error. The unconditional color probabilities also have uniform relative error o(1) compared with 2^(−r), by the fixed-modulus effective prime number theorem; a product of O(log X) such factors still has relative error o(1). Thus S,T,S∩T all have their exact model probabilities to relative error o(1), even though some are exponentially small in r.

The B+1 probability is the intersection term itself. For B subtract twice that intersection from the sum of S and T; the subtraction is separated from complete cancellation uniformly for r≥3, by the explicit model formulas. For B−1 use the complement of S∪T, bounded away from zero for r≥4. At r=3 the triangle has either a sink or no mixed outgoing neighborhood. This completes the relative rank law without a total-variation assertion for the full tournament at logarithmic size.
