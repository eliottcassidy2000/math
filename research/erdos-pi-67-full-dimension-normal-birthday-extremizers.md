# Full-dimensional sharp birthday extremizers with fair binary block statistics

Status: proved as a strengthening of the [multiscale local-lemma construction](https://github.com/eliottcassidy2000/math/commit/1b9a50b9469f72029a11fafe8476727d55525825). No claim of novelty for the general local lemma. The statement concerns decimal Cantor points, not pi.

There is a set of transcendental pure 6/7 decimal numbers x of Hausdorff dimension log_10(2), all satisfying beta(x)=log_2(10), for which each binary block of length r occurs with limiting frequency 2^(-r) in their re-coded decimal digit tapes. Thus optimal lacunary pair separation coexists with full binary normality, maximal subword complexity, and full Cantor dimension. The ordinary fair Bernoulli measure instead assigns almost every point beta=2 log_2(10).

## Proof

Keep the events, weights a_m and M_m of the previous note. For each finite initial subfamily F of the countable forbidden events, write mu_F for the fair product measure conditioned on avoiding F. The asymmetric local lemma verifies that this conditioning has positive probability. The standard conditional form of that lemma says, for any event A depending on a finite coordinate set,
```
mu_F(A) <= Pr(A) * product_{E in F touching supp(A)} (1-a_length(E))^(-1).
```
For clarity, split F into events touching A and events disjoint from A; the joint avoidance of disjoint events is independent of A. The denominator for subsequently avoiding all touching events is at least the displayed product without reciprocals, by the lemma's usual induction Pr(E | avoidance of any subset of other events)<=a_length(E).

If A is any prescribed first K bits, the number of length-m events meeting these K coordinates is at most min((M_m+1)^2,2Km(M_m+1)). For T=floor(log_2 K/2), the sum of their weights is bounded, uniformly in F, by
```
O(2^T) + O(K sum_{m>T} m*2^(-f(m)/2)) = o(K).
```
This is the same two-scale estimate as in the existence proof. In particular there is a deterministic function epsilon(K)->0 such that
```
mu_F([w]) <= 2^(-K)*exp(K*epsilon(K))
```
for EVERY binary word w of length K.

Take a weakly convergent subsequence of mu_F as the finite families exhaust the events. The binary product space is compact and cylinders are clopen; hence the limit probability mu retains the cylinder bound and gives probability one to the avoidance of every forbidden event. The previous proof then gives beta exactly log_2(10) throughout its support. Each cylinder shrinks to a point; the bound gives zero mass to every singleton, thus also to the countable algebraic numbers.

The decimal coding map is bi-Lipschitz between the binary ultrametric d(b,c)=10^(-j) (first difference at digit j) and its image: distance lies between (8/9)10^(-j) and (10/9)10^(-j). For every s<log_10(2), the cylinder bound is at most C_s*10^(-sK). An interval of length at most 10^(-K) meets only a bounded number of length-K cylinders, since distinct ones have gaps at least (8/9)10^(-K). The mass distribution principle gives dim_H >=s for every s<log_10(2); the 2^K cylinders of diameter 10^(-K)/9 give the matching upper bound.

To get normality of the binary tape, fix a word of length r and tolerance delta>0. Under the fair product law, the probability that the first K bits have its empirical frequency discrepant by delta is at most C_(r,delta)*exp(-c_(r,delta) K). Split start indices into r residue classes: the block indicators in each class are mutually independent Bernoulli variables of mean 2^(-r); a union bound and Hoeffding give the estimate, with endpoint O(r/K) ignored for large K. Since the bound on every cylinder gives an inflation factor at most exp(o(K)) for ANY event on the first K bits, the bad probabilities under mu are summable in K. Borel-Cantelli for countably many r, words and rational delta proves fair block frequencies mu-almost surely.

Restrict mu to this full-measure set of normal and transcendental points. The same mass-distribution bound holds, proving the assertion.

## What this does and does not distinguish

For all such numbers every continuous function on the binary shift space has time averages equal to its fair Bernoulli integral, by uniform approximation by finite-cylinder functions. In particular fixed-lag decimal energy tests and finite carry-free observations have exactly their usual Bernoulli limiting statistics while the growing-window closest-pair exponent is only log_2(10). The fixed-lag/growing-lag distinction is essential. In combination with the separate maximal-complexity multiplier rigidity by Riemann, the exceptional multipliers of these points are exactly powers of ten. Neither full binary normality nor generic transcendence forces more than two decimal digits.

Three historical source-pinned mechanisms:
- [March S306 staircase effective dimension](https://github.com/eliottcassidy2000/math/commit/41713632a3fb94cdbacbe04ed3bb3881b4af9a09) distinguishes a distance-profile dimension from the ambient staircase geometry. Here we use a genuine infinite metric dimension, proved by cylinder mass instead of the finite graph's size/diameter proxy.
- [June HYP-3560 shared-arc second moment](https://github.com/eliottcassidy2000/math/commit/5116b345b19f09f143b5d9e59f87816130174253) reads overlap before applying concentration. We need control of all overlapping bad words simultaneously, then transfer exponential concentration through a subexponential conditioning surcharge.
- [THM-3027 Bernstein capacity tangency](https://github.com/eliottcassidy2000/math/commit/8594b303a77d5370422db7252e380b1b5d267f36) compares exponential entropy budgets across all mass fractions. The counterpart here is a uniform per-cylinder entropy-loss budget o(K), permitting full dimension even under a zero-Bernoulli-measure restriction.

The next pi-specific test is not another fixed word-frequency law: it is a genuinely expanding-horizon estimate for the shift orbit or a structured rational approximation criterion. The supplied preprints' statements about e and E-values do not imply these for pi.
