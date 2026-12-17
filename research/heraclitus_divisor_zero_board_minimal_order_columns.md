# Minimal marked columns for the multiplication-zero divisor order

This answers the partial-column question from the [first-42 divisor-wedge atlas](https://github.com/eliottcassidy2000/numerology/blob/46a265188ecf8854df3a4cc3ed9f97152933acd6/papers/hardy-first-42-naturals-proof-atlas.md). Consider the completed labelled zero-comparison board: at row r and column j its bit is 1 iff n divides rj. Keep every marked row gcd class that is a nontrivial proper divisor of n, and only a selected set of column classes. We ask whether comparison of the retained row neighborhoods by inclusion still recovers divisibility on *all* those rows. This is an order-embedding test, not a question about numerical rank or merely distinguishing row labels.

Let n have at least two distinct prime divisors and write n=∏pᵢ^eᵢ. Exactly Ω(n)=Σeᵢ distinct column gcd classes are necessary and sufficient, and the unique minimal list of classes is
```
c = n/pᵢ^k   for all i and 1 <= k <= eᵢ.
```
For sufficiency, replace each column of gcd c by the mark q=n/c. The row test becomes q|r. The listed q's measure each prime exponent at all its thresholds. Thus if the retained ones for r are included in those for s, every exponent of r is at most the corresponding exponent of s, and r|s. The other direction holds for every column list.

For necessity, for the threshold pᵢ^k compare r=pᵢ^k with s=n/pᵢ^(eᵢ−k+1). Both are nontrivial proper divisors as there is a second prime. Yet r does not divide s. The only q that divides r but not s is pᵢ^k itself, since all other divisors of r are pᵢ^j with j<k and s contains the exponent k−1. Therefore no other column class can witness this failed direction of inclusion. This proves uniqueness simultaneously for all thresholds.

At n=42 the effective marked columns are exactly 21,14,6 (testing 2,3,7). Choosing one physical nonzero residue for each of these three gcd classes gives (2−1)(3−1)(7−1)=12 minimum physical banks, since a gcd c occurs φ(n/c) times. With an arbitrary n as above this count is ∏ᵢ∏_{k=1}^{eᵢ}φ(pᵢ^k). At n=p^a the reduced row classes form a chain of a−1 elements, so only the interior thresholds k=2,…,a−1 are necessary and sufficient; the endpoints are absent on the reduced board. For a≤2 no columns are needed to reproduce order on the singleton or empty row set.

The test presupposes a completed marked board: the comparisons for each chosen column and each retained row must actually be available. A literal triangular 1/8 wedge that loses some entries cannot be substituted without a recovery rule. This proof reconstructs a finite order, not an algorithm for factoring an unmarked integer or establishing an arithmetic-hierarchy conjecture.
