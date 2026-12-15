# Finite wheel cutoff and sampling without replacement

The [all-failure law with the cutoff taken first](https://github.com/eliottcassidy2000/math/blob/003250a1aa9980891143bd55893081e70a99defa/research/gilbreath-wheel-many-endpoints-rare-hard-moment-laws.md) extends uniformly to jointly growing sample size and maximum modulus. Let D be uniform among odd integers 11≤D≤X. Let R(D) be the proportion of full-wheel endpoints attainable with at most three flips, and let C≈1.06067769 be the [deterministic liminf constant](https://github.com/eliottcassidy2000/math/blob/374efe60e27116e6006dc44d7b359310f2e37ab9/research/gilbreath-wheel-extremal-constant-and-average-three-flip-density.md).

Let m,X tend to infinity along any sequence and put Y=min(log m,log log X). For independent uniform endpoints sampled **on one wheel**, the probability that all require four flips satisfies
```
−log E_X (1−R(D))^m = (C+o(1)) m/sqrt(Y).
```
Conditioning on all failures gives R(D)sqrt(Y)→C and log log N(D)/Y→1 in probability, where N(D) retains the powers of 3 and of inert primes occurring to exponent at least two. Thus the chosen wheel is asymptotically extremal for its own active modulus.

If the endpoints must instead be **distinct**, declare all-failure impossible on a wheel with too few endpoints. The same formula holds when m=o(X²). At any fixed saturation fraction m/X²→θ∈(0,1), the sharp replacement is
```
−log Pr(all m distinct endpoints fail)
  = (C+o(1)) X² log(1/(1−θ))/sqrt(log log X).
```
In that regime the conditioned wheel itself satisfies D/X→1, not just log log N(D)/log log X→1.

## Uniform bounds and a finite reservoir

The [moving rare-band proof](https://github.com/eliottcassidy2000/math/blob/e96c0069edb91f94a2a6865dce329fdf5fe5f0ef/research/gilbreath-wheel-three-flip-double-exponential-left-tail.md) gives the ingredients even outside its stated moving band. For any κ<C and 0<δ<1/2, uniformly in X and for all sufficiently small r,
```
Pr_X(R(D)≤r) ≤ B_δ exp(−δ exp(exp(κ²/r²))).
```
Indeed the deterministic lower bound for R implies a wheel with R≤r is doubly exponentially large in 1/r², so its distinctness error O(1/D) is o(r). Then U(D)=U(N(D))≤r+o(r), and the deterministic lower bound for U forces N(D)≥exp(exp(κ²/r²)). The uniformly bounded empirical δ-moment of N(D) gives the inequality. Also the deterministic minimum over odd D≤X is at least (C−o(1))/sqrt(log log X): the finitely many small D have positive R, and for large D use monotonicity of log log.

For a lower-bound reservoir fix η>0, and choose a fixed b<1 so close to 1 that C/sqrt(b)<C+η. Take the explicit primorial-power core M from the extremal proof with prime cutoff y=exp(bY) and exponents ceil(log y) (including at 3). Then
```
U(M) ≤ (C+η)/sqrt(Y),
log M = exp(bY+o(Y)) = o(m/sqrt(Y)),
M = X^o(1).
```
In any interval [(1−a)X,X] with fixed a∈(0,1), odd multiples of M occupy fraction (a+o(1))/M of the full odd sample. Every one has R(D)≤U(D)≤U(M).

## Sampling with replacement

If Y=log log X, the deterministic minimum gives the upper bound on the expectation. If Y=log m, set r=(C−η)/sqrt(Y) and choose κ between C−η and C. The uniform small-fraction bound is then exp(−m^(1+c)) for some c>0, so splitting at r gives the same upper estimate. Conversely, restrict to the finite reservoir and use (1−U(M))^m; its density penalty has negative log o(m/sqrt(Y)). Taking η down to zero proves the formula.

For conditional concentration of R use the same rare-set bound (or impossibility) on the lower side, and the weight exp(−m(C+η)/sqrt(Y)) on the upper side. Once R(D) is concentrated, U(N(D))=R(D)+o(R(D)). The deterministic lower envelope for U forces log log N(D)≥(1−o(1))Y in probability. The reverse bound is deterministic when Y=log log X. When Y=log m, the uniformly bounded δ-moment of N makes log log N(D)>(1+c)Y cost exp(−δ m^(1+c)), negligible under the tilted law. These assertions imply U(N(D)) sqrt(log log N(D))→C, so the earlier exact extremizer criteria apply in probability.

## Sampling without replacement

For a wheel with K=D² endpoint states and enough failing states, the failure probability is
```
∏_{j=0}^{m−1} (1 − R(D)/(1−j/K)).
```
It is always bounded above by (1−R(D))^m. For m=o(X²) and in the reservoir with D≥X/2, each denominator is 1−o(1) uniformly, and the resulting lower estimate retains the with-replacement leading exponent.

For m/X²→θ in (0,1), use K≤X² in the denominator and the deterministic lower bound on R(D). The log inequality log(1−u)≤−u and the Riemann sum yield a uniform lower bound on minus log probability with leading exponent C X² log(1/(1−θ))/sqrt(log log X). For the reverse bound restrict to the reservoir [sX,X] with sqrt(θ)<s<1 and now Y=log log X. Its density cost is negligible. There K≥s²X², and all denominators are bounded away from zero. The quadratic error in the log product is O(X²/Y), leaving upper leading constant (C+η)s² log(1/(1−θ/s²)). Take s↑1 and η↓0. Finally the function u↦u log(1/(1−θ/u)) strictly decreases for θ<u≤1, by its expansion θ+Σ_{k≥2} θ^k/(ku^(k−1)). Thus D≤sX for a fixed s<1 has a strictly worse exponent (or yields zero probability), proving the additional localization.

Archive moves: the [terminal Type II packet](https://github.com/eliottcassidy2000/math/commit/3b99c9b7b035eb3e504d85c860bd09127450eb78) keeps a designated arithmetic event under a size cutoff; the [connected cactus reservoir](https://github.com/eliottcassidy2000/math/commit/e04c64f9395cc9bb99160656e5a4c2ba7468c3c9) separates a compact controlling register from its ambient number of choices; the [distinct-index Pollock four-run](https://github.com/eliottcassidy2000/math/commit/d04e2df7303383763f10870c42d265967b770203) keeps distinctness as a physical constraint rather than replacing it with repetition. Here the distinction changes the leading constant at fixed saturation. These are full-wheel sign-edit laws, not prime-gap laws.
