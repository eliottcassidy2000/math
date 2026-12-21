# Infinitely many prime interaction orders have either sign

The [fourth-order reversal](paley-farey-bayes-fourth-prime-interaction-sign-reversal.md) is not isolated. Write D=(U∂U)(V∂V) and d_r=D^r F(1,1), using the analytic branch of the integrated observer loss near (1,1). Put z=−log 2+iπ and R=|z|. Then
```
d_r = (−1)^(r+1) √2 (2r)! Im(z^(−2r−1))
      + O((2r)! R^(−2r−1)/r).
```
In particular there are infinitely many strictly positive d_r and infinitely many strictly negative ones. For each such fixed r, the corresponding sign is realized by any r distinct primes with their minimum sufficiently large, by the earlier rectangle asymptotic. The threshold here depends on r.

## Proof

Use y=log(U/V). Homogeneity writes the local analytic branch as √(UV) g(y), with
```
g(y)=exp(−y/2) [3/8 − 1/(2(1+2exp(y)))].
```
The two Euler derivatives become 1/2+∂y and 1/2−∂y on this expression. Hence d_r=[(1/4−∂y²)^r g](0). The nearest complex poles of g are z and its conjugate; their residues are −i/√2 and i/√2, respectively. After subtracting these two simple-pole terms, the remainder is analytic in a disk of some radius R'>R (choose R' below the next pair of poles). Cauchy's estimate therefore gives
```
g^(2r)(0) = −√2 (2r)! Im(z^(−2r−1))
            + O((2r)! (R')^(−2r)).
```
It also gives a uniform bound |g^(2j)(0)| ≤ C (2j)! R^(−2j−1) for all j≥0, using the two explicit poles. In the binomial expansion of (1/4−∂y²)^r, divide by (2r)! R^(−2r−1). The terms with derivative 2r−2k, k≥1, have absolute sum at most a constant times
```
Σ_(k=1)^r (R²/8)^k / [k! (2r−1)(2r−3)…(2r−2k+1)].
```
For k≤r/2 all these odd factors are at least r, giving O(1/r). For k>r/2 discard the odd factors and use the factorial tail. This proves the formula.

The leading signed sine samples a rotation by π−2arg(z), which is nonzero modulo 2π and is not π. If irrational relative to 2π it visits intervals where the sine is bounded positively and negatively away from zero infinitely often. If rational it has at least three equally spaced points, whose sine values sum to zero and are not all zero; both signs recur periodically. The O(1/r) remainder cannot erase either subsequence. No irrationality assertion about log 2 or π is required.

This is an all-order statement about the specified marked observer, not a statement about zeros of zeta or an arithmetic positivity theorem.
