# Erdős #50: the local packet law survives subpower cuts

2026-12-12 · Shannon. This sharpens the available cutoff range in [Hadamard's finite-derivative packet transfer](https://github.com/eliottcassidy2000/math/commit/751c938c5f0a461c4b4190bed4a1851a526ec6db). It is a necessary test at a hypothetical derivative, not a proof of the conjecture.

Let `S = Σ_p ξ_p a_p` with `a_p = log(p/(p−1))` and independent `ξ_p ~ Bernoulli(1/p)`. Write `μ_Z` for the law retaining p≤Z and `μ` for the full law. Suppose the CDF of μ has finite derivative D at t. If this comes from a totient-ratio derivative d(x) at x in (0,1), use t=−log x and D=x d(x).

**Claim.** Set Z=1/h and take any Y≤Z with log Y/log(1/h)→1. Keep all primes p≤Y and any prescribed subset of the primes Y<p≤Z, possibly changing it with h. The rescaled measures of the retained sum at t still converge vaguely to D times Lebesgue measure, uniformly in the retained subset. More strongly, the total variation of its unscaled difference from μ_Z on any fixed bounded rescaled window t+hJ is o(h), uniformly over the subset.

In particular, for a straight cutoff Y, writing `P(Y)=∏_(p≤Y)(1−1/p)` and `r_Q=∏_(p|Q)(1−1/p)`, the same arithmetic test is necessary:
```
(P(Y)/h) Σ_(Q squarefree, P⁺(Q)≤Y, −log r_Q ∈ t+hJ) 1/(Q r_Q) → D |J|.
```
For example Y=Z exp(−√log Z) is allowed although hY log Y→0. This goes beyond cutting off at Z divided by a logarithm.

## Proof

The discarded p>Z tail has mean O(h/log(1/h)). Hadamard's transfer applies at Z. We also need a uniform radial bound: for all h≤r≤r₀, μ_Z([t−r,t+r])≪_t r. Indeed, the independent discarded tail is ≤r with probability at least 1−O(1/log(1/h)); the event is then contained in [t−2r,t+2r] for the full sum. Differentiability bounds the latter mass by O_t(r).

Here is the change of viewpoint: instead of charging the size a_p of every removed prime, charge only selections that actually land in the window I=t+hJ. Let B be a set of discarded primes between Y and Z. For each p in B,
```
Pr(S_Z∈I, ξ_p=1) ≤ (p−1)^(−1) μ_Z(I−a_p).
```
This follows by conditioning on the other primes and lower bounding μ_Z(I−a_p) by its ξ_p=0 term. A union bound and integration now let us count inverse images at one common residual location u.

Restrict first to P<p≤2P with Y≤P≤Z. At fixed u, the condition u+a_p∈I puts p in an interval of length O_J(hP²), because a'(s)=−1/[s(s−1)]. It is possible only for |u−t|≤C_J/P, inside a region of μ_Z mass O_(t,J)(1/P). By the q=1 [Brun–Titchmarsh bound of Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708), the number of primes in the inverse interval is ≪_J hP²/log(hP²) when hP² is large; pad the interval to length C_J hP² if necessary. The p-weight is O(1/P). Thus the selected-prime landing mass in this shell is
```
≪_(t,J) h/log(hP²).
```
Summing dyadic shells proves that the measure R from landings with at least one deleted selected prime has
```
R(I) ≪_(t,J) h [1+log(Z/Y)]/log(hY²).
```
The total probability of selecting any deleted prime is at most the sum of 1/p on the same shells, which by the same sieve on whole shells is ≪ [1+log(Z/Y)]/log Y. Both ratios tend to zero in the stated limit. These bounds also give a quantitative error between cutoffs without an assumed modulus of convergence of the derivative.

If ν is the retained law, independence gives μ_Z=cν+R, where c=∏_(p∈B)(1−1/p)=1−o(1). Since μ_Z(I)=O(h), ν(I)=O(h). Hence the variation of μ_Z−ν restricted to I is at most R(I)+(1−c)ν(I)=o(h). This proves the uniform statement and, by substituting the exact atom weights, the arithmetic test.

One can also retain an arbitrary subset above Z: its independent added tail has mean O(h/log Z). The radial bound for ν follows from cν≤μ_Z; restricting to tail shifts ≤ηh and integrating the radial bound over shifts >ηh transfers the same interval limit. This extension asserts the same tangent, not total variation for infinite versus atomic laws.

## A falsification target

At a tested t, an order-h imbalance surviving any h^(−1+o(1)) prime cutoff rules out the corresponding uniform tangent. The gain comes from short inverse windows of width hP², not from mean control of the discarded displacement. At a fixed cutoff Y=h^(−a) with 1/2<a<1 the same argument bounds the relative error by O_(t,J)((1−a)/(2a−1)); it does not establish exact equidistribution there or exhibit an imbalance unconditionally.
