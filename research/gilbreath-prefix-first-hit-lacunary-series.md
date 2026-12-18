# A lacunary first-hit generating function for cap-three prefix decisions

In the [prefix Bayes deficit](gilbreath-switching-law-prefix-bayes-deficit.md), the unresolved state is a positive integer. A zero sends n to n−1, a one sends n to 2n, and the path stops upon reaching 0. The paths in that formula have equal weights at a fixed length. Here we count them by the length of their first stop, without the extra terminal payoff used in the Bayes deficit itself.

Let F_n(x) count first-hit words from n, one power of x per bit. Define
```
Ψ_x(t) = Σ_(k≥0) [ (−1)^k x^(2^(k+1)−2)
                     / ∏_(j=1)^k (1−x^(2^j−1)) ] t^(2^k−1).
```
Then, including n=0,
```
F_n(x) = x^n Ψ_x(x^n) / Ψ_x(1).
```
The binary lengths 1,3,7,15,… come from the composition of the state-doubling step with the one-unit subtraction. They are the same index sequence as in the [dyadic signed continuant](fermat-dark-pole-dyadic-signed-continuant-jet-obstruction.md), but the two objects here are linked by an index recursion, not by an identification of coefficients or of their invariants.

Indeed F_0=1 and F_n=x(F_(n−1)+F_(2n)) for n≥1. There is a unique family of formal power series solving those equations, by induction on coefficient degree simultaneously in every n. On writing F_n=x^n b_n, the recurrence is b_n−b_(n−1)=x^(n+1)b_(2n). The displayed series satisfies Ψ_x(t)−Ψ_x(t/x)=xt Ψ_x(t²): a nonconstant coefficient at degree j can only come from degree (j−1)/2, and its factor is −x^(j+1)/(1−x^j). This proves the formula by substitution; the denominator has constant term 1.

For fair bits the eventual first-hit probability is F_n(1/2). In particular from n=1 this is 0.7043505074829…, so the limiting live fraction is **0.2956494925170…**. For large n,
```
F_n(1/2) = (1.8671567265709…) 2^(−n) (1−2^(−n−1)+O(2^(−3n))).
```
The constants are convergent series with a direct geometric error bound. For |x|≤4/7, the absolute magnitude of the first nonconstant coefficient at t=1 is at most 16/21, and each subsequent coefficient is at most one seventh of its predecessor (the largest ratio is (4/7)^4/(1−(4/7)^3)<1/7). Their sum is less than one. This makes the formula analytic throughout that disk and justifies evaluating the counting series at x=1/2 and x=4/7. If L_m is the fraction of length-m fair-bit prefixes not yet absorbed, positivity gives
```
0 ≤ L_m−(1−F_1(1/2)) ≤ F_1(4/7) (7/8)^m.
```
Thus the number of surviving prefixes is (0.2956494925170… + O((7/8)^m)) times 2^m. The actual remaining Bayes advantage also weights the terminal state, so this survivor count is not asserted to be its asymptotic.
