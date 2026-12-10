# Exact height-capacity staircase for every odd power

December 10, 2026. [Gauss's cubic capacity staircase](https://github.com/eliottcassidy2000/math/commit/80d0b9fd72ea374a738e14f304c8d81716df0645/05-knowledge/results/cubic_haar_distinct_board_deterministic_capacity_staircase_20261210.md) uses a 1+2 witness budget per eligible prime. For arbitrary fixed odd degree e, the budget is the entire interval of item sizes 1 through e−1. The [Coffman–Courcoubetis–Weber perfect packing theorem, Thm. 1](https://www.cs.columbia.edu/~coffman/webpapers/BP1.pdf#page=2) gives the sharp capacity staircase with no wasted volume. An independent prime labelling of the bins loses only O(1) coefficients to conflicts.

Fix odd e≥3 and 0<α≤1/(e−1). Write K=floor(1/α), and let N=N(B) count eligible primes p≤B^α, namely gcd(e,p−1)=1. The least number of distinct positive coefficients ≤B whose independent e-th-power sum is Haar at all those primes is
    [e(e−1)/(2K)+o(1)] N.
For α>1/(e−1) it is impossible for large B, since a prime beyond the height ceiling cannot get its required valuation e−1. In particular at the ceiling the cost is e/2 coefficients per eligible prime, extending the cubic 3/2 rule.

## Haar witnesses are exactly the undelayed shifts

The [exact null-band formula](harmonic_exact_null_bands_all_shifted_monomials_20261210.md) says that at each eligible prime a slot of valuation b kills precisely the conductor progression starting at b+1 with stride e. Since a convolution is Haar iff every nonzero Fourier coefficient vanishes, each of the e residue classes of conductors must start at its first positive representative. Equivalently the board must include among its coefficient valuations each of 0,1,…,e−1 at that prime. Any additional slots leave Haar unchanged. There is no square exception since e is odd.

## The lower bound counts item capacities, not averaged logarithms

Choose fixed sufficiently small ε>0 so (K+1)(α−ε)>1. The eligible primes above B^(α−ε) comprise (1−o(1))N by the prime number theorem in fixed progressions; e odd ensures a positive density class, for example p≡2 mod e. For each such prime keep one witness of each valuation j=1,…,e−1. A coefficient carrying a collection of these witnesses of total exponent >K would exceed B, since the primes are all larger than B^(α−ε). Thus the e(e−1)/2 witness units per prime require at least their total divided by K many coefficients. This also proves the impossibility above the height ceiling by the individual highest-valuation witness.

## Exact perfect packing, and distinct coefficient labels

For s=e−1 the bin packing theorem states that K copies of each item size 1,…,s can be put into exactly s(s+1)/2 bins of capacity K, filling every bin, whenever s<K. For s=K the same conclusion follows by complementary pairs i,K−i along with singleton K's, or by grouping across two such batches if a middle item needs even multiplicity. Therefore N copies of each size use [s(s+1)/(2K)]N+O_e,K(1) bins, after handling a bounded incomplete batch separately.

Assign the N eligible primes independently and uniformly by random permutations to the N addresses of each item size j. A bin might put two different sizes on the same prime, making it fail as a valuation witness. For each bin there are O_K(1) pairs of addresses and each conflicting label equality has probability 1/N. There are O_e,K(N) bins, so some labelling has only O_e,K(1) bad bins. Replace each bad bin by its individual single-prime-power items. This bounded repair removes all conflicts.

Every resulting coefficient is the product of its assigned p^j, so lies below (B^α)^K≤B. Each valuation j appears at the intended prime. The coefficients are distinct: a duplicate nonempty product would reuse at least one identical ordered item (p,j), which was assigned only once. Valuation zero at a given target prime is present because that prime marks only e−1 bins while the number of bins grows without bound. This closes the upper bound. The construction is deterministic by choosing any labelling with the proved bounded conflict count, or by minimizing the same expected count via conditional expectations.

The perfect-packing step depends only on the exponent sizes, and the arithmetic step uses the assignments of primes as distinguishable colors. It is a height-budget statement for local Haar output, not a lower bound on how many positive targets any of these sums can represent.
