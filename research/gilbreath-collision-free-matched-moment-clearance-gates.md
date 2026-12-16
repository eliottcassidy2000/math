# An exact clearance gate at every matched moment order

This extends the [two-live-site gate](https://github.com/eliottcassidy2000/math/blob/5e24a33bef15c1d7c6c8a8854a6d5376fbb430e4/research/gilbreath-collision-free-equal-mean-wheel-majorization.md). Consider two replacement banks of r collision-free steps; their rates are x_i and y_i. The joint survival of k specified sites is t_k=∏(1−kx_i), and likewise u_k for the other bank. Suppose they match through k=r−1. Move all shared steps ahead of the replacement bank, and let J count the live sites entering it. For any payoff φ on counts, the expected difference (new minus old), conditional on J=j, is

```
(j)_r [∏y_i−∏x_i] · Σ_{i=0}^r (−1)^i binom(r,i) φ(j−i)
```

for j≥r, and zero otherwise. In particular the clearance difference is exactly **r! (∏y_i−∏x_i) Pr(J=r)**. The formula permits arbitrary distributions of J as long as the replaced banks are collision-free for the common entering masks. Matched mean and variance do not determine exact clearance, and the effect of the next hidden moment appears at its corresponding live count, not at all counts.

**Proof.** The degree-r survival polynomials agree at 0,1,…,r−1. Their difference at k is (−1)^r(∏y_i−∏x_i)(k)_r. Conditional on j, the factorial moment expansion of the count PGF about z=1 has coefficient binom(j,k)t_k in (z−1)^k. Consequently the PGF difference is (j)_r(∏y_i−∏x_i)(1−z)^r z^(j−r), by the binomial theorem, proving both assertions. For unequal arbitrary banks, the clearance difference is also exactly Σ_j Pr(J=j)(−1)^j Δ^j(u−t)(0), where Δ is the forward difference in the survival-polynomial index.

**First three-step example.** Abstract eligible-class counts (9,14,22) and (10,11,27) both have singleton survival 26/33 and pair survival 20/33. With exactly three entering sites their clearance probabilities are 1/462 and 1/495, respectively, with gap 1/6930. Under a common preceding bank the gap is exactly Pr(J=3)/6930. If four or more sites enter, neither short bank alone can clear them. Another pair is (7,15,16) vs (8,9,28). These are categorical eligible-class sizes rather than a claim that these low moduli occur in the shift-thirty wheel. An exhaustive scan of the 695,520 three-subsets of primes 335<q≤1450, using a=q−11 as in the shift-thirty chart, yielded no such double tie. Replay by hashing the pair of reduced fractions ((a−1)(b−1)(c−1)/(abc), (a−2)(b−2)(c−2)/(abc)) across all triples.

This is an exact conditional CRT result, not a primality statement.
