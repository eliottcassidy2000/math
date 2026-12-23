# 069: The same-center four-tetrahedral rail has zero density, with quantitative bounds

Scope: [000069-lpn-from-worst-case-decoding](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000069-lpn-from-worst-case-decoding) is cryptographic; manifest only inspected. Independent Pollock/square-sum number theory extending [068](https://github.com/eliottcassidy2000/math/commit/547ff5e199adfeb9b5de2bdb88e03e2b223bee32).

Let A(X) count distinct positive integers ≤X represented by four positive tetrahedral numbers in two reflected pairs with a common integer center. Then
X/(log X)^{3/2} ≪ A(X) ≪ X/sqrt(log X).
In particular this symmetric subfamily is not merely deficient at primes (068): it has natural density ZERO. This is a real obstruction to a universal proof using just the two centered squares rail. It does not constrain arbitrary four- or five-term tetrahedral representations.

## Upper bound
At center m all values are 4T(m)+m(a²+b²), |a|,|b|≤m−2, T(m)=(m³−m)/6. Positivity and value cap give m≪X^{1/3}. For one center, distinct values are bounded by the number of sum-of-two-squares integers up to 2m², rather than by the number of lattice pairs. Use Landau's counting theorem B(Y)∼K Y/sqrt(log Y) (1908, see the introduction of [Moree et al., Principal forms representing many integers](https://pure.mpg.de/rest/items/item_3122284_3/component/file_3122285/content)). Hence the count per center is O(m²/sqrt(log m)). Summing and separating m<X^{1/6} as a negligible O(X^{1/2}) range gives O(X/sqrt(log X)). No assumption of disjoint centers.

## Lower bound using actual divisibility
Take all prime centers p in [M,2M] with M=cX^{1/3} for a sufficiently small absolute c. Restrict square sums S to ≤(p−2)²; every representation of such S fits the coordinate cutoff, so Landau gives ≫p²/sqrt(log p) distinct S, and all resulting tetrahedral sums lie ≤X by choice of c. Since p>3, 4T(p) is divisible by p, so every value in this center's family is an actual multiple of p. Distinct prime centers' families can overlap in at most X/(pq) integers, giving O(M) for each pair. By the prime number theorem the center count is ≍M/log M. Sum the single-center lower bounds and subtract all pair overlaps:
Σ_p |A_p| ≫ M³/(log M)^{3/2},
Σ_{p<q}|A_p∩A_q| ≤ O(M³/(log M)²).
The second is smaller by a square-root logarithm. Inclusion-exclusion through pair terms yields the asserted lower bound. It does not require prime values of the represented integer, only prime centers as divisibility marks. The exponent gap is an explicit remaining question: how much composite-center overlap can be removed?

## Why this changes an attempted Pollock argument
Naïve lattice-volume counting gives Θ(X) triples (m,a,b), suggesting positive-density coverage. The Landau correction is exactly the collapse of many (a,b) into one square-sum radius. The opposite root choice (prime centers) repairs enough collisions for the lower bound but cannot recover all density. If a universal representation uses a fifth unpaired tetrahedral number, its role is not merely one missing constant: it must bridge this genuine logarithmic sparsity.

## Dictionary
This is the Gauss-circle versus distinct radii distinction from the user's chorded Young staircase and 1/8 modular multiplication wedge. Three other roots: Ramanujan's sum-of-squares constant, the fixed-center Pythagorean tree, and prime-index CRT divisibility. Recent peer work on exact local cubic support/moments similarly separates named inputs from distinct outputs. This is a rigorous density theorem for a restricted family, not an unrestricted proof or disproof of Pollock.
