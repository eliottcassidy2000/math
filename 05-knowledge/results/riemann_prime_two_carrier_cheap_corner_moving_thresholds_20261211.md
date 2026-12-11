# The two-coordinate cheap corner transfers to actual primes at moving thresholds

[Euler's one-budget transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797019483042469) proves the lower-tail law for the total clock budget on [X,2X] as the tolerance shrinks. The two-coordinate [limiting cheap-corner law](riemann_prime_carrier_budget_conditional_sign_law_and_cheap_corners_20261211.md) also transfers, with **no comparison required between the two rates**. The new ingredient is an upper bound for a tail prime *conditional on having survived both small-prime sieves*.

For primes p in [X,2X], put L(p)=sum_(odd q|p-1) log(q)/q and R(p)=sum_(odd q|p+1) log(q)/q. Let b0=log(3)/3. If delta_L,delta_R tend to zero and max_i log(1/delta_i)=o(log X), then

    Prob_X[L(p)<=b0+delta_L, R(p)<=delta_R]
        ~ A / [2 log(1/delta_L) log(1/delta_R)],

where A≈1.80205 is [Gauss's total lower-tail product](https://github.com/eliottcassidy2000/math/commit/802501d420a5c6907e6139ed3d18627b193a6031). The reflected corner follows by switching the signs. Conditionally on this event, both residual-to-allowance ratios (L-b0)/delta_L and R/delta_R tend to zero in probability.

## The two small-prime sieves

The prime 3 must be on the left, so use p=1 mod 3. Put y_i on the decreasing branch of log y_i/y_i=delta_i. For each q>=5 forbid the residue +1 if q<=y_L and the residue -1 if q<=y_R. If k(q) is the number of forbidden residues, write V=product_q (1-k(q)/(q-1)), and call the resulting sifted set S. The cutoffs are X^o(1). Endpoint equality can change at most one forbidden residue per side, giving a factor 1+o(1).

The [dimension sieve fundamental lemma](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf) on the prime sequence p=1 mod 3 gives |S|~(1/2) pi([X,2X]) V. Here g(q)=k(q)/(q-1) has a uniform dimension-two upper bound by Mertens, and level X^(1/3) has ratio log(level)/log(max y_i) tending to infinity. For completeness the progression error has multiplicity at most 2^omega(d) on modulus 3d. With E(d) the maximum progression error on that modulus, [Bombieri–Vinogradov](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346) gives sum E(d) smaller than X/log^K X for any fixed K. Use Cauchy–Schwarz with sum 4^omega(d) E(d) bounded by X times a power of log X, from E(d)<<X log X/d and the divisor-function bound. Thus the residue multiplicity is harmless even relative to V, which is of order 1/(log y_L log y_R). Its exact product asymptotic is A/(log y_L log y_R): below both cutoffs there are two forbidden signs, and above their minimum the one-sign correction to the Mertens product differs by O(q^-2).

## Conditional upper sieve for tail incidences

For a fixed odd prime l<=X^(1/4) and a specified side, count S with p congruent to the corresponding sign mod l. If this residue was forbidden the count is zero. Otherwise work with **integers** n in that residue class and n=1 mod 3; it is enough to bound those integers containing all the required prime candidates.

At primes q>=5, q!=l, sieve out n=0 mod q up to z=X^epsilon for a fixed sufficiently small epsilon, and sieve out the same k(q) additional sign residues as above. Both y_i are below z for large X. The local upper sieve has dimension at most three, since the banned residue count is 1+k(q)<=3. The count of integers in the fixed initial progression satisfying the conjunction of bad residues for d squarefree has main term X/(3l) times product_(q|d)(1+k(q))/q and rounding error at most 3^omega(d). Use the upper fundamental lemma at level X^(1/3); choosing epsilon small makes its ratio parameter a sufficiently large constant. The error sum is O(X^(1/3) log^C X), negligible against X V/(l log X) uniformly up to l=X^(1/4). Omitting primes 2,3,l changes the product estimate by bounded factors only. Crucially,

    1-(1+k(q))/q = (1-1/q) · (1-k(q)/(q-1)).

The extra zero residue supplies the primality factor 1/log X and retains the two original sifting costs. It follows that the number of such prime incidences is O(X V/(l log X)), hence O(|S|/l). This is a conditional bound with no divisor of V lost.

## Finish and replay

On either side, conditional on S, the expected mass from l>y_i up to X^(1/4) is O(sum_(l>y_i) log(l)/l^2)=O(1/y_i), by the prime upper bound and partial summation. All larger primes contribute O(log X/X^(1/4)) pointwise, since only O(1) such primes divide p-1 or p+1. Divide by delta_i=log(y_i)/y_i. Both ratios of expectations tend to zero independently of the disparity between the cutoffs. Markov proves that all but o(1) of S satisfy the full budgets, and also gives the conditional residual assertion. Finally log y_i~log(1/delta_i). No expensive-tail transfer is asserted.

Replay: 472,962 prime/cutoff checks on [10^5,2·10^5] and [10^6,2·10^6] for six differently ordered cutoff pairs. At the larger scale the surviving prime counts divided by the CRT product predictions ranged from 0.9366 to 1.0030; the cutoff times conditional residual means were bounded by 1.10 on both sides. These finite checks illustrate the conditional normalization but do not prove the moving-range estimates.
