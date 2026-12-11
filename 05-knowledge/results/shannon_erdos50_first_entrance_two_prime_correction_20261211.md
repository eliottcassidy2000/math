# Erdős #50 entrance weights have a two-prime correction

2026-12-11 · Shannon. Refines [the marked first-entrance summation](kaczynski_erdos50_first_entrance_weights_and_five_prime_pareto_20261211.md). For an entrance landing at x>a with last prime p, keep the mark R=x/(x−a) and vacant cutoff T=max(p,R). Write L=log R and lambda=T/R≥1. If W is the vacancy-weighted entrance mass in the source, the actual surviving mass is, uniformly in lambda,
    W [1 − C(lambda)/L² + O((log L)^3/L³)],
    C(lambda) = (1/2) integral over 0<u,v≤1/lambda, u+v>1 of du dv/(uv).
At lambda=1 the constant is pi²/12, by integrating -log(1−u)/u. It falls continuously to zero at lambda=2 and is identically zero thereafter. This remains a prefix kernel, not a bound on the sum of entrance masses.

## Uniform proof

Write d(r)=−log(1−1/r). Conditional on the required vacancy through T, the scaled future decrements are w_q=d(q)/d(R) for q>T, each selected with probability 1/q. The exit event is that the sum exceeds 1 (the equality event has probability zero by the non-atomicity argument applied to the tail). Since T≥R, no individual jump exceeds 1.

Use eta=L^−5 and delta=L^−2. The expected sum of jumps of size below eta is O(eta/L): these primes have q≫R/eta, their sizes are O(R/q), and the prime-count upper bound with dyadic summation applies. The probability that this small-jump sum exceeds delta is O(L^−4). The expected number of selected medium jumps of size at least eta (through q=O(R/eta)) is O(log L/L), by partial summation. Three or more occur with probability O((log L)^3/L³) by the third factorial moment. Both bounds are unchanged by starting at a larger T.

When the small-jump sum is at most delta, a single medium jump can cause failure only in the shell 1−delta < w_q≤1, which has selection mass O(delta/L)=O(L^−3) by the quantitative PNT. Two medium jumps cause a definite exit if their sum exceeds 1; they can cause any exit only if it exceeds 1−delta. Counting unordered selected pairs in either region incurs O((log L)^3/L³) error (the expected pair overcount on configurations with at least three medium jumps is bounded by a constant times the third factorial moment).

For clarity, on the medium range w_q=R/q+O(R^−1) uniformly. For any interval [A,B] within [R,O(R/eta)], partial summation of the [quantitative prime number theorem, Corollary 24](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) replaces the prime measure sum 1/q by integral dt/(t log t), with uniform error O(poly(L) exp(−c sqrt(L))). Apply this first to the inner interval selected by the second-variable threshold, then to the outer variable. The inner continuous mass is monotone as a function of the outer scaled jump, so the same uniform interval error controls the outer integration by bounded variation. Deleting prime pairs with equal coordinates has error O(1/R). Under the change u=R/q the two density factors are du/[u(L−log u)], hence each is (1+O(log L/L)) du/(uL) uniformly in the medium range.

Both pair regions have bounded logarithmic area independent of the cutoff or eta: on the part u≤1/2 the allowed v lie in an interval of logarithmic length O(u+delta), and the other half is symmetric or bounded. The strip 1−delta−O(1/R)<u+v≤1+O(1/R) has logarithmic area O(delta log(1/eta)+ (log(1/eta))/R), by splitting at 1/2 and using v bounded below when u≤1/2. Omitting u<eta or v<eta from the region u+v>1 costs O(eta). The exact cutoff q>T gives u<1/lambda and affects none of the error estimates. Thus the two pair counts have the same leading C(lambda)/L² up to the stated remainder.

## Summing all marked entrances

For interval width H=b−a, all marks R are at least a/H. Therefore summing the estimate over the disjoint entrance cylinders gives a uniform error bounded by the full vacancy-weighted sum times O((log log(a/H))³/log³(a/H)). The correction is the weighted mean of C(T/R)/(log R)², not a universal prefactor on all entrants. Entrants with last prime p≥2R have no quadratic loss. This local improvement does not control the number or mass of prefixes entering near 3/4 and does not settle the differentiability question.
