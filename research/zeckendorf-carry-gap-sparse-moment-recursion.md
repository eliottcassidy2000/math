# A sparse recursion for all carry-chamber moments

The [rough-tape collision law](./zeckendorf-rough-adjacency-collision-constant.md) evaluates the constant C by enumerating 2^H finest cells. [Hadamard's named gap-law decomposition](https://github.com/eliottcassidy2000/math/blob/fa75350978688db9f9d18f8745daee131a12b806/research/hadamard-zeckendorf-gap-law-two-atoms-and-prime-adjacency.md) lets us replace this with one update per level. Unlike multiplying one-cut marginal distributions, the update keeps their exact dependence.

Put α=(sqrt(5)−1)/2, a_h=floor((2^h−1)α), b_h={(2^h−1)α}. A uniform 2-adic label R carries cut b_h exactly if R≡a_h mod 2^h. To process level h, form the deterministic ordered set

    B_h={0,1} ∪ { b_j : 1≤j<h and a_h≡a_j mod 2^j }.

The older cuts on the entire new cylinder are precisely B_h. Let l_h< b_h<r_h be the consecutive enclosing points. Set x_h=b_h−l_h, y_h=r_h−b_h. Thus level h splits a single gap x_h+y_h into its named left/right subgaps x_h,y_h on a set of measure 2^(-h). No other gap changes. This follows from the cylinder inclusion of lower-level residues, rather than any independence assumption.

For any continuous f on [0,1], the expected sum over gaps truncated at H is

    M_H(f) = f(1) + Σ_(h=1)^H 2^(-h) [f(x_h)+f(y_h)−f(x_h+y_h)].

This evaluates all moments while never enumerating binary leaves. The sorted gap at any level can be found by scanning preceding levels for matching residues and choosing the enclosing neighbors, costing O(H²) arithmetic comparisons and O(H) storage overall. The same split formula works for bounded test functions, with tail error at most 3||f||∞·2^(-H). Taking f to be the indicator of a set and dividing the limit by two recovers the uniform-chamber gap law. Taking f(t)=t times an indicator gives the phase-weighted law directly.

## Collision constant, 38 decimal places

For f(t)=t² one has M_H=1−Σ 2^(1−h)x_h y_h and the unsummed decrement is between 0 and 2^(-H−1). Using H=128, exact rational interval arithmetic gives

    0.64600586118533362274293293119130138404
      < C <
    0.64600586118533362274293293119130138405 .

Certificate recipe: set D=10^100 and L=(isqrt(5D²)−D)//2. The integers L,L+1 bracket αD by signs of X²+DX−D². At each h≤128 the two ends give the same floor a_h. Store b_h as the numerator interval [(2^h−1)L−a_hD,(2^h−1)(L+1)−a_hD]. Congruence tests are integral and enclosing comparisons are unambiguous because retained intervals are strictly separated in each scan. Lower and upper products for x_h y_h come from the two interval endpoint products. Sum with common denominator 2^128 D² and subtract a further D²/2 in the lower numerator for the unsummed decrement. Scaling the resulting fraction bracket by 10^38 gives the displayed endpoints by outward rounding.

More generally M(t↦t^r) gives all the multi-tape collision constants. For natural-log entropy use f(t)=−t log t and put f(0)=0. The chamber entropy of a phase-uniform seed at depth K is exactly log(2^K)+M_K(f); each split increases the correction by 2^(-h) times the parent gap times the binary entropy of the fractional split. This gives an entropy correction with error at most log(2)·2^(-H). The corresponding chamber entropy for a uniformly drawn *rough seed* differs by o(1), even at growing K: write the relative cell errors as e_J=o(1) uniformly; the log(2^K) term cancels by normalization, and the remaining contribution is bounded by sup|e_J| times the uniformly bounded phase mean of |log(2^K|J|)| plus sup|log(1+e_J)|.

In particular the shared marked prime in [the concurrent overlap construction](https://github.com/eliottcassidy2000/math/commit/27ecdbb3679f81ea5f09a53d21a6f904e8767474) is not a consequence of a marginal carry law: the same seed can fix two different inclusion roles for one prime. The present recursion is the simpler complementary point that even a single carry seed has dependent levels, yet the entire joint dependency relevant to a gap observable is determined at the newly inserted cylinder. It does not claim a distribution theorem for all-consecutive-prime tapes.
