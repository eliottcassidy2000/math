# Typical marked chart counts grow like the log with exponent (log 20)/6

For the degree-five frozen determinant obstruction let a(M) be the number of extendible marked charts mod M. It is positive for every M but there is no rational global lift. [The mean count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/556fdd6bbde61202cd14eb9d1f430c7ced4ec452/sources/mean-extendible-charts-two-dedekind-poles.md) is asymptotic to a constant times log X for M uniform through X. [Euler's second moment](https://github.com/eliottcassidy2000/absolute-shtuka/blob/98f7a76a74444fee74cf327fad887eced66714d7/sources/extendible-chart-second-moment-six-dedekind-poles.md) grows much faster. The typical order is different from both.

**Proved.** Write μ=log(20)/6 and σ²=(log 5)²/6+(log 2)²/3. For M uniform in {1,…,X}, the variable
```
(log a(M) − μ log log X) / sqrt(σ² log log X)
```
converges to the standard Gaussian. In particular a(M)=(log X)^(μ+o(1)) in probability, where μ≈0.499289. The 20 here is the product 5·2² read on the six-element Galois group, not an aliquot or period equality.

## Proof

The exact local inventory has finitely many corrections at 2,23,13249, bounded in logarithmic weight even for arbitrary exponent. At other primes the logarithmic weights b_p are log 5, 0, log 2 on the identity, transposition, and 3-cycle classes. Thus log a(M)=∑_(p|M) b_p+O(1), uniformly in M. Chebotarev and partial summation for the fixed S3 splitting field give ∑_(p≤T) b_p/p=μ log log T+O(1) and ∑_(p≤T) b_p²/p=σ² log log T+O(1), with class densities 1/6, 1/2, 1/3. This step can use the fixed-field prime theorem for the Chebotarev sets; no uniformity in fields is needed.

Take Y=X^(1/(log log X)^(1/4)). At most (log log X)^(1/4) prime divisors of M exceed Y, so they contribute a deterministic o(sqrt(log log X)) to the centered normalized variable. For p≤Y compare the divisibility indicators with independent Bernoulli variables B_p of probabilities 1/p. Every fixed moment of the centered weighted sum differs from its independent counterpart by o(1) before normalization: for any tuple of at most r primes expand the centered product, use E∏_(p in J) 1_(p|M)=1/∏_(p in J)p+O(1/X) for distinct J, and sum O_r(Y^r/X) with weights bounded. The independent centered sum has variance σ² log log X+O(log log log X), since ∑ b_p²/p² converges. Its cumulants of each fixed order r≥3 are O_r(log log X), by the bounded summands and the 1/p event probabilities. After normalization they vanish; the Gaussian moments determine the limit. Changing the truncated centering to μ log log X costs only O(log log log X), completing the proof.

## All positive integer moment orbit counts

On the five roots let the cubic set have three points, the quadratic set two. On ordered j-tuples there is one orbit with order-two stabilizer (all entries the same cubic point), and 2^(j−1) orbits with order-three stabilizer (all entries quadratic). Everything else has trivial stabilizer. Therefore the number of split-field copies appearing in the corresponding first-order Dedekind factorization is (5^j−3−2^j)/6, and the total pole order is (5^j+3+2·2^j)/6 for j≥1. For completeness: a tuple with two distinct cubic entries has trivial stabilizer, as does a tuple containing both types since order-two and order-three stabilizers intersect trivially. The local collision factors change only constants. This gives all positive integer moment exponents via the same Euler-product argument as the second moment. The Gaussian proof instead keeps the logarithmic weights; moment poles alone would not identify a typical chart count.
