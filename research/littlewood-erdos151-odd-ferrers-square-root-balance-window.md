# Odd weighted Ferrers profiles: the exact even theorem yields a square-root exclusion window

Dec 22, 2026. Builds on [all-even Fourier AM–GM optimum](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30), [Euclid's all-order asymptotic localization](https://github.com/eliottcassidy2000/math/commit/21dbeaac9c6f4ab119ce58fd9d5d4106b11e9c99), and [Gauss's independent Beta/Bernoulli Gaussian integral](https://github.com/eliottcassidy2000/math/commit/69fb5050cfe113afe07265a02b6226af7cf16d39). This substantially cuts the remaining odd sign-count search. Exact balanced optimality at all odd row counts remains open.

For m=2n+1, take the symmetrized profile k positive equal weights t/k and l=m-k negative equal weights -(1-t)/l, k<=l, as allowed by the earlier concavity reduction. Write k=n-d, l=n+d+1. Let J_s be the **exact** even minimum of F at 2s rows:
```
J_s = (4^s/binom(2s,s)-1)/(2s).
```

**Theorem.** Every optimizing odd profile satisfies
```
d <= (sqrt(2/3)+o(1))*sqrt(n).
```
Equivalently |k-m/2| <= (1/sqrt(3)+o(1))*sqrt(m), improving O(m^(3/4) sqrt(log m)). The result is global over weights, using the proved exact even minima, not an extrapolation of finite comparisons.

## 1. Two unequal Fourier shores

For independent Bernoulli(p) summands of this profile, use f_p(s)=|1-p+p exp(is)| as before. With a=t/k, b=(1-t)/l, characteristic modulus equals f_p(sa)^k f_p(sb)^l. The two-term AM–GM inequality gives
```
1-Re phi_Y(s) >= 1-f_p(sa)^k f_p(sb)^l
 >= [1-f_p(sa)^(2k) + 1-f_p(sb)^(2l)]/2.
```
Integrate against 2/(pi s²) and then over p with measure dp/p. The first summand is exactly rescaled from the balanced 2k profile, the second from 2l. One obtains the **finite lower bound**
```
F_(k,l)(t) >= t J_k + (1-t) J_l.
```
In addition F>=|2t-1| by applying Jensen inside the independent Bernoulli integral. For a directly computable finite exclusion not requiring asymptotics, minimize the maximum of these two lower bounds over t in [0,1]; since J_k>=J_l the intersection on t<=1/2 gives
```
min_t F_(k,l)(t) >= (J_k+J_l)/(2+J_k-J_l).
```
If this rational lower bound exceeds J_n, the profile is impossible as an optimizer. It is a finite test using just central binomial coefficients.

## 2. The odd balanced construction is pointwise equal to its even partner

This simple independent Bernoulli coupling also strengthens the prior permutation-average deletion identity. Let X be the sample mean of n Bernoulli(p) variables and Y the sample mean of an independent set of n+1. Delete a uniformly chosen observation from the latter sample and call its new mean Y'. Conditional on the original sample, Y' takes the two adjacent n-grid values (j-1)/n and j/n, with mean Y. The first sample mean X belongs to the same n-grid, so |X-y| is linear throughout that adjacent interval (possibly with a kink at an endpoint only). Hence E[|X-Y'| | X,Y]=|X-Y| exactly. Unconditionally Y' is another independent n-sample mean. Thus their absolute-deviation identity holds separately for every p, not merely after the beta integral, proving the odd balanced upper candidate F=J_n by t=1/2.

## 3. Narrowing the asymptotic sign-count window

By the previous Gaussian asymptotic the optimizing k/n tends to 1, i.e. d=o(n), and t-1/2=o(n^-1/2) (the asymptotic objective has unique zero-drift balanced minimizer; the quantitative theorem gives an even stronger bound on t). There is a universal competitor of cost J_n, by the preceding deletion identity. Thus the two-shore inequality gives
```
0 >= J_k+J_l-2J_n + (2t-1)(J_k-J_l).
```
Put c=sqrt(pi)/2. From the exact central binomial formula and its recurrence
```
a_s=4^s/binom(2s,s),  a_(s+1)=a_s*(2s+2)/(2s+1),
J_s=(a_s-1)/(2s)
```
one gets, either by Stirling with the recurrence or by direct finite differencing,
```
J_s-J_(s+1) = (c/2+o(1)) s^(-3/2),
J_(s-1)-2J_s+J_(s+1) = (3c/4+o(1)) s^(-5/2).
```
For clarity the exact first difference is a_s/[2s(2s+1)]-1/[2s(s+1)]; subtract two successive such expressions and use a_s~sqrt(pi*s) for the second. This avoids differentiating an unquantified Stirling remainder.

Uniformly for d=o(n), summing the positive second differences over the symmetric d-step interval gives
```
J_(n-d)+J_(n+d+1)-2J_n
 = (3c/4+o(1)) d² n^(-5/2) - (c/2+o(1)) n^(-3/2).
J_(n-d)-J_(n+d+1) = (c/2+o(1))(2d+1)n^(-3/2).
```
Hence the t-dependent term in the displayed necessary inequality is o((d+1)n^-2). If d/sqrt(n) were unbounded, the positive d²/n^(5/2) term dominates both negative and drift terms, a contradiction. Having shown d=O(sqrt(n)), the drift is o(n^-3/2). Multiply the necessary inequality by n^(3/2)/c to obtain
```
0 >= (3/4+o(1))d²/n - 1/2 + o(1).
```
This proves d/sqrt(n)<=sqrt(2/3)+o(1). It does not determine d at the remaining lattice scale.

## Scope and archive dictionary

The finite rational test and the square-root window are consequences of honest two-shore Fourier inequalities, not of numerical median extrapolation. This leaves only O(sqrt(m)) possible odd sign counts asymptotically.

- [All-order even optimality](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30) supplies the exact J_s, not a Gaussian surrogate.
- [Gilbreath two-shore simplex palette](https://github.com/eliottcassidy2000/math/commit/a7ce67f55150a8e0a73f5f2da5096d713b904dd0) keeps two separate shores and one precise scalar bound, analogous to the two Fourier factors here.
- [March probability-independent runner variance](https://github.com/eliottcassidy2000/math/commit/c85035fd0bf149aa719f29738871494d7ba2d302) warns that a favorable variance scale still leaves a lattice-scale optimization. Here the exact signed norm prices that scale without yet resolving the residual adjacent sign counts.

This is progress towards the all-row local weighted Ferrers tariff only, not a global graph-clique transversal proof.
