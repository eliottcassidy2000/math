# Effective odd Ferrers comparison on the equal-mass shore: k>=144 suffices

Dec 22, 2026. Takes the exact jump-interval/CDF-square argument in [Gauss's eventual proof](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055) and quantifies its final fixed-mass comparison with elementary constants. This advances the effective finite-gap problem after [our exact even](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30) and [eventual odd](https://github.com/eliottcassidy2000/math/commit/1fa06df8ae8902188c546fba2b68dd07e5f48f36) proofs.

**Finite theorem.** Suppose odd row count m=k+l, k<=l, and equal total sign masses t=1/2. Write d=l-k. If

    k >= 144,       3 <= d <= k/16,

then its weighted Ferrers edit tariff is **strictly smaller** than the balanced odd tariff. This is an explicit sufficient test, not a limiting inequality and not an effective cutoff for arbitrary mass t. The remaining challenge is now to force t=1/2 and d<=k/16 beyond a verified row threshold.

## 1. An exact uniform budget for the omitted energy

Set n=(m-1)/2 and J_s=(a_s-1)/(2s), a_s=4^s/binom(2s,s). J_s is decreasing and strictly discretely convex. Indeed

    J_s-J_(s+1)=a_s/[2s(2s+1)] - 1/[2s(s+1)] >0,
    (J_s-J_(s+1))-(J_(s+1)-J_(s+2))
      =3a_s/[2s(2s+1)(2s+3)] -1/[s(s+1)(s+2)] >0.

For the second positivity, the required bound a_s>2(2s+1)(2s+3)/(3(s+1)(s+2)) follows for s>=2 since a_s>=8/3 and the RHS is strictly <8/3; s=1 is immediate. For the first, a_s>=2>(2s+1)/(s+1).

The exact even-shore average for the equal-mass profile is (J_k+J_l)/2. By discrete convexity and k+l=2n+1, this is at least (J_n+J_(n+1))/2. If this profile were optimal its CDF-square energy E would satisfy

    E <= J_n-(J_k+J_l)/2
      <= (J_n-J_(n+1))/2
      < sqrt(pi)/(8 n^(3/2)) <= sqrt(pi)/(8 k^(3/2)).       (1)

For the strict bound use the Wallis inequality a_s<sqrt(pi(s+1/2)). A quick proof: a_s/sqrt(s+1/2) increases to sqrt(pi), since a_(s+1)/a_s=(2s+2)/(2s+1) and its squared normalized ratio is 4(s+1)^2/((2s+1)(2s+3))>1. Similarly a_s/sqrt(s) decreases to sqrt(pi), so a_s>sqrt(pi s). The limits follow directly from Stirling. Now a_n/[4n(2n+1)]<sqrt(pi)/(8 n^(3/2)), proving (1).

## 2. The exact disjoint jump bound with a single explicit sum

At t=1/2, two binomial grid steps are a=1/(2k) and b=1/(2l). The X-grid jump i at ai is inside the adjacent Y-grid cell at fraction theta_i={i d/k}. Distinct X jumps meet disjoint cells because a>=b. Minimizing the squared CDF difference over the two parts of each cell gives beta-integrated cost at least

    E >= b sum_i theta_i(1-theta_i) J_(k,i),
    J_(k,i) = binom(2i,i) binom(2k-2i,k-i)/(2i binom(2k,k)).

For completeness: the probability mass at the jump is Delta_i(p)=binom(k,i)p^i(1-p)^(k-i). The cost bound is b theta_i(1-theta_i) Delta_i(p)^2; integrate it against dp/p. The beta factorial evaluation gives the displayed coefficient.

Using both Wallis inequalities above and k-i+1/2<k when i>=1 gives the uniform lower bound

    J_(k,i) >= sqrt(k)/[2 sqrt(pi) i sqrt(i+1/2) sqrt(k-i+1/2)]
             >= 1/[2 sqrt(pi) i sqrt(i+1/2)].

Retain only 1<=i<=floor(k/d); for these theta_i=i d/k unless it is an integer, at which endpoint theta(1-theta)=0 anyway. Put A=k/d. Since d>=3, these intervals all lie strictly within the common finite grid. Thus

    E >= d/(4lk sqrt(pi)) sum_(i<=A) (1-i/A)/sqrt(i+1/2).

The summand decreases on [1,A], hence the sum is at least its integral there. For x>=1,

    1/sqrt(x+1/2) >= 1/sqrt(x) - 1/(4x^(3/2)),

by the tangent line to (1+u)^(-1/2). Integrate (1-x/A) times this bound. The full integral of the first term over [0,A] is (4/3)sqrt A; the lost [0,1] portion is <=2, and the second term's integral over [1,A] is <=1/2. We obtain

    E k^(3/2) >= sqrt(d)/(3sqrt(pi)) *
                  [1-(15/8)sqrt(d/k)]/(1+d/k).            (2)

## 3. A concrete universal comparison

For x=sqrt(d/k) in [0,1/4], the function x(1-(15/8)x)/(1+x²) is nondecreasing: derivative numerator 1-(15/4)x-x² is nonnegative, reaching zero only at 1/4. Thus for each k with d<=k/16, the RHS of (2) is minimized at d=3. That value increases with k and for k>=144 is at least

    sqrt(3)/(3sqrt(pi)) * [1-(15/8)sqrt(3/144)]/(1+3/144)
      > sqrt(pi)/8.

The final inequality follows e.g. from 8sqrt(3)-15/4 > 3pi(49/48), using sqrt(3)>1.732 and pi<22/7. This contradicts (1), proving the finite theorem.

The constant 144 is a comfortable exact cutoff for this simple analytic certificate, not asserted to be optimal. Unlike a proof using uniform asymptotics near the p=0 endpoint, every inequality here holds at its specified finite dimension.

## Scope and three archive routes

This does not solve the remaining arbitrary-weight odd profiles: it turns the final equal-mass near-balanced step into a concrete criterion. A proof that the optimizer is pinned to equal mass within d<=k/16 beyond a moderate effective threshold would leave only a finite census, and no lattice-limit estimate would remain in that final step.

- [144 incoming Collatz square shell](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/collatz-144-decimal-lifts-five-adic-shell.md): an arithmetic significance of 144, distinct from this conservative threshold.
- [Central-binomial Gilbreath crown correction](https://github.com/eliottcassidy2000/math/commit/a6f12f2281076da5138d273da7f29eb5569bc9a0) suggests retaining the full first discrete correction rather than leading asymptotic only.
- [Clamped grid-port theorem](https://github.com/eliottcassidy2000/math/commit/f9b8e9bdac2739b5fbafea9287fa45eb1ef7bd2c) motivates retaining the named smaller-grid cell for each jump; disjoint physical intervals allow the exact sum.

No unrestricted Erdős #151 proof is claimed.
