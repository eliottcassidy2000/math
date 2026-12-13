# More than finitely many spare marks: the entropy law for fair XOR rejection

Use the [optimal layer matching](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da) and the [fixed-spare Krawtchouk/Hermite law](https://github.com/eliottcassidy2000/math/commit/ce273bb741f393a34de07cfe353c78bb44333e23). For N fair independent marks and a prescribed XOR ignoring r of them, let L(N,r) be the minimum rejection probability under the condition that the *same* deterministic rule is fair at every common bias. The layer formula holds and can be attained by word-dependent single swaps. Uniformly in 0≤r≤N,
```
log L(N,r) = −(N/2) H(r/N) + O(log(N+1))
```
where H(x)=−x log x−(1−x)log(1−x). In particular when r/N→ρ with 0<ρ<1, the exact exponential rate is H(ρ)/2. This is complementary to the fixed-spare Hermite limit, which resolves the polynomial scale more finely.

**Upper bound.** At fair bias W~Bin(N,1/2), write K_r(W) as the sum of all products of r distinct independent sign marks. These products are pairwise orthogonal and each has squared mean one. Thus E K_r(W)^2=binom(N,r), and
```
L(N,r) = E|K_r(W)|/binom(N,r) ≤ 1/sqrt(binom(N,r)).
```
The calculation keeps the distinct subsets; multiplying independent estimates for individual marks would give zero and miss the whole rejection cost.

**Lower bound from a single shell.** If N=2m and r=2j, take w=m. The generating polynomial is (1−z²)^m, so |K_r(w)|=binom(m,j). If N=2m and r=2j+1, take w=m−1: the polynomial is (1−z²)^(m−1)(1+z)^2, and |K_r(w)|=2 binom(m−1,j). If N=2m+1 take w=m for both parities; the polynomial is (1−z²)^m(1+z), giving |K_r(w)|=binom(m,floor(r/2)). These choices always give a nonzero coefficient, including the endpoints (the zero-width case can be ignored). Each selected shell has probability at least 1/(2(N+1)), by central maximality and the ratio between the neighboring two binomial coefficients. In every case the displayed coefficient has logarithm (N/2)H(r/N)+O(log(N+1)), uniformly: the standard uniform binomial entropy estimate follows by taking the most probable term of Bin(s,k/s), and changing s or k by O(1) in sH(k/s) changes it by O(log(s+1)), including endpoints. The single shell already gives the matching exponential lower bound after dividing by binom(N,r).

There is an exact symmetry L(N,r)=L(N,N−r) even at nonfair bias, since K_(N−r)(w)=(−1)^w K_r(w) by complementing the chosen coordinates. For a fixed total number N of marks, balancing their two roles is therefore optimal at the level of the fair-bias exponent: the best exponential rate is (log 2)/2, attained asymptotically by halves. This does not assert exact finite monotonicity or a deadline algorithm; for fixed r, use the Hermite law instead.
