# A lower envelope for finite-depth Collatz inverse-fiber minima

**Status: proved.** This is a lower bound at finite odd depth, not a stationary representative construction. Principia was read-only. The result complements the seminar's exponential upper bounds and optimized logarithmic gain rather than redoing the upper split.

Let T(x)=(3x+1)/2^{v2(3x+1)} on positive odds. At depth r choose the least positive odd start in each nonempty fiber of T^r. Write δ_r for the density of these starts among positive integers; choosing the least 3-free start instead also satisfies the bound below. Set a=log₂3 and g(a)=a log₂ a−(a−1)log₂(a−1). Then

    δ_r ≥ c · r^(−5/2) · 2^((g(a)−a)r)
        = c · r^(−5/2) · (0.9465045768…)^r.

Here c>0 is absolute, with either interpretation of the starts.

## 1. A ballot rotation keeps the affine carry in a short interval

Set A=floor(ar). There are binom(A−1,r−1) positive compositions (a₁,…,aᵣ) of A. Put s_j=a₁+⋯+a_j, s_0=0. In every cyclic rotation orbit of the words, cut immediately after a maximum of s_j−jA/r, j=0,…,r−1. The rotated composition has s_j≤jA/r≤ja throughout. Each orbit has size at most r, so at least binom(A−1,r−1)/r compositions have this property. The affine identity and its ballot cap are

    2^A T^r(x)=3^r x+C,    C=Σ_{j=0}^{r−1} 3^{r−1−j} 2^{s_j},
    0<C≤r 3^{r−1}.

Distinct words of fixed A have distinct C: after stripping the first j terms, the next 2-adic valuation is precisely s_j, since its coefficient is odd and every later term has greater valuation. The endpoint congruence is 2^A y≡C (mod 3^r); C is odd, so collisions of C between these words are spaced by at least 2·3^r. A residue gets at most 1+floor(r/6) ballot words. Thus at least binom(A−1,r−1)/(r(1+floor(r/6))) endpoint residues are hit.

## 2. Replacing a witness by the least start cannot lower its density contribution

Every valuation word has one odd starting cylinder mod 2^{A+1} (iterate the affine branch conditions), and maps that progression onto the odd endpoint progression in its congruence class mod 3^r, up to its initial cutoff. Given an endpoint residue, let B be the least total of a word hitting it. For each fixed B there are finitely many compositions, and ties are broken by largest C. This ordering is valid for all sufficiently large y even across unbounded budgets: uniformly for every word of budget b,

    C / 2^b ≤ Σ_{j=0}^{r−1} 3^{r−1−j} / 2^{r−j} = (3/2)^r−1.

Thus once y>2((3/2)^r−1), a higher-budget b>B cannot beat a budget-B word when that word is available. For a hit class we have B≤A. Its winning starts form a progression of spacing 2^{B+1} up to finitely many exceptions, and hence contribute at least 2^{−A−1}. Progressions from different endpoint classes cannot share starts. For 3-free starts, refine the endpoint class into three lifts modulo 3^{r+1}. Each witness's starts change by 2^{A+1} as the odd endpoints advance by 2·3^r, so exactly two lifts are usable. In each usable lift the winner total is at most A; its spacing is 3·2^{B+1}. Across different original classes the lifts stay disjoint. This costs only a factor of 2/3 in the lower bound.

Finally binom(A−1,r−1) is of order r^{−1/2}2^{g(a)r} by Stirling. With the two polynomial losses from rotation and bounded carry multiplicity, this proves the stated lower envelope.

## Bridges and scope

- [Ferrers square-sum fork and Zeckendorf strip](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md): compositions are staircase boards and the maximal-cut rotation puts their cumulative boundaries below a fixed diagonal.
- [Pants cuff gluing](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/pants_boundary_holonomy_20261011b.md): equality of boundary classes alone does not identify words. The bounded integral carry gives the exact counting cost of forgetting the lift.
- [Aliquot divisor-lattice controls](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/session83_aliquot_divisor_grammar_20261028/check_lattices.py): count quotient classes only after bounding fiber multiplicity; a count of addresses is not a count of distinct outputs.
- [Principia Collatz frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) and [Weil's upper height envelope](https://github.com/eliottcassidy2000/math/blob/e086258b2e3701e703415398c0950d7bc2f91623/research/weil-principia-collatz-height-bound-optimized-log-gain.md) motivate the complementary lower test. The lower and upper exponents need not be sharp. Winning at every finite depth for some starts is not a single positive start winning at all depths.
