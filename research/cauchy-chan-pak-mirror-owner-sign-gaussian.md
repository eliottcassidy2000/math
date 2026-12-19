# A uniform Gaussian law for mirror-fixed paths over independent owner signs

For any sequence of owner tournaments U on m pairs, m→∞, assign all edge signs and seam signs independently and uniformly as in [the exact variance decomposition](https://github.com/eliottcassidy2000/math/blob/b31775204b043bfc9062fdf5503d7fe3f9d89863/research/cauchy-chan-pak-mirror-owner-sign-variance.md). Let X be the mirror-fixed Hamilton path count and let d_v be the owner outdegrees. Then, uniformly in the owner tournament,

    E X=m!,
    Var(X)/(m!)² = 4 Σ_v binom(d_v,2)/(m²(m−1)²) + O(m^−2),
    (X−m!)/sqrt(Var X) ⇒ N(0,1).

The leading relative variance is asymptotically 1/(2m) for regular or almost-regular owners and 2/(3m) for transitive owners. This is an independent-sign ensemble, not a distribution over the constrained Paley cross masks. It concerns the fixed part only, not the entire tournament path count.

## Why one-token terms dominate

For any proposed half-order, its lift count is the product of factors 1+χ over its doubled-owner constraints, where χ is +1 for agreement and −1 for conflict. For an interior token at v with two neighbors a,b the character is minus the product of the two corresponding owner signs; the minus is because one arc enters v and one leaves it. A seam token is also a signed product of two named signs, one being the seam sign. Tokens in one order have distinct owners. Therefore the character for any nonempty compatible token set is a distinct Walsh monomial: within each owner it records either no signs or exactly the two named signs. Orthogonality gives the exact variance sum N(S)² and makes the one-interior-token part orthogonal to every other part.

There are at most binom(m,k)·(m²/2)^k choices of k interior tokens, with exactly 2k distinct required edges if compatible. The path-forest formula bounds their occurrence probability in a uniform order by 2^k/(m)_(2k), with (m)_r the falling factorial. Since (m)_r≥(m/e)^r for all 0≤r≤m, their normalized variance contribution is O((C/m)^k/k!) for an absolute C. This entire series for k≥2 is O(m^−2).

A compatible seam token adds one required edge, requires its component to come last in a specified orientation, and can occur at most once. There are O(m²) choices for it. With k interior tokens the same bound uses denominator (m)_(2k+2): there are 2k+1 constrained edges and the last contracted component is pinned. Summing these terms gives O(m^−2), even including the single seam term.

A single interior token occurs in precisely 2(m−2)! orders. There are Σ_v binom(d_v,2) choices. This proves the leading coefficient; Jensen gives its lower-order-scale bound from mean outdegree (m−1)/2, and the regular and transitive examples are obtained by direct summation. In particular the dominant normalized variance is uniformly bounded below by a positive constant times 1/m.

## Independent owner blocks give the central limit theorem

Let ε_va be the independent fair signs on the d_v edges owned by v. The one-interior-token component is

    −2(m−2)! Σ_v Σ_{a<b among outneighbors of v} ε_va ε_vb.

Different v give independent centered blocks. The inner sum is ((Σ_a ε_va)²−d_v)/2, with variance binom(d_v,2) and fourth moment O(d_v^4), by expanding the eighth moment of a Rademacher sum. The sum of fourth moments is O(m^5), whereas the squared total block variance has order at least m^6. Lyapunov's condition follows uniformly. Finally the orthogonal remainder has variance O((m!)²/m²), a vanishing fraction of the leading variance, so it does not affect the Gaussian limit.

In particular the exact owner tournament enters the leading fluctuation only through its degree-square sum. Named longer forest overlaps still affect finite moments, and a Paley cross-mask orbit is a correlated signing family to which this Gaussian law cannot be applied without a separate argument.
