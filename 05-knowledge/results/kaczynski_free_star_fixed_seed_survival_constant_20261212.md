# The fixed-seed free-star survival constant exists

[Hadamard's uniform run-length comparison](https://github.com/eliottcassidy2000/math/blob/ee4d220b088cd099c6f03d9d4fbb1829833460c0/05-knowledge/results/hadamard_unrestricted_star_uniform_run_survival_adaptive_crt_20261212.md) proves the single exponential rate R_q and an error uniform in the run length. It also implies a sharper fixed-seed assertion when the uniform tail estimate is used after a moving cut: for every fixed initial half-polynomial f (and also for a uniform starting core) there is a finite positive C(f) with
```
S_(m,k;f) = C(f) R_q^k · (1+O_q(1/((m+k+1)log(m+k+2)) + eta_q^(floor(k/2)))) ,
```
where eta_q<1. Constants in the relative error need not depend on the chosen initial f of degree m. The leading constant does depend on the starting order and polynomial. This is a killed-kernel statement, not a Markov claim after the first failed free-star test.

## Uniform tail started at a specific boundary

Use the exact killed-path weight from the linked result. Force the first polynomial to be a given degree-M polynomial F. Its future trial polynomials remain independent uniform at their successive prescribed degrees before tilting. The increasing CRT cutoff gives exactly the same retained portrait law as the independent-prime path started with deterministic presence bits of F. Hadamard's pair-normalization argument still applies to every tail edge not incident to the forced boundary: take local expectation under the adjacent uniform factors; the fixed boundary is just a fixed presence bit in one of the outer interactions. Their omitted total error is O_q(1/((M+1)log(M+2))) as before.

At the single boundary edge a discarded prime p must divide F, so its collision probability before tilting is at most a_p=q^(-deg p), rather than a_p². Under the low tilt there is only a bounded local normalization cost, by the same Jensen estimate with one random trial polynomial. Hence it costs O(a_p²) in expected negative log weight. There are at most M/(D+1) distinct factors of F of degree>D, where q^D is comparable to M. Their total is still O_q(1/((M+1)log(M+2))). This is the only change needed for a deterministic boundary, in both the finite and independent-prime models.

For the infinite independent-prime tail from F, its normalized survival at time l is
```
C_infty(F) · (1+O_q(eta_q^l)),   C_infty(F)=product_p A_(1[p|F])(a_p).
```
Here rho and lambda are the Perron and second eigenvalues of the two-state local transfer, and A_s=(g_(s,1)−lambda)/(rho−lambda) with g_(0,1)=1, g_(1,1)=1−a². Both A_s=1+O(a²), positive and bounded away from zero, and sup |lambda|/rho≤eta_q<1. Absolute summability of the a² terms proves uniformity of the relative convergence for every F.

## Cut, take the limit, then move the cut

At time T in the exact killed path let P_T be its boundary trial polynomial and W_T its prefix survival weight (the starting polynomial may be fixed or sampled). Define
```
C_T = R_q^(−T) E[ W_T C_infty(P_T) ].
```
Applying the deterministic boundary estimate conditional on P_T gives, uniformly for all k≥T,
```
S_(m,k)/R_q^k = C_T (1+O_q(1/((M_T+1)log(M_T+2)) + eta_q^(k−T))),
```
where M_T=floor((n+T)/2). The family on the left is bounded above and below by positive constants by the same estimate at T=0 (use the logarithmic comparison if the initial order is small). For fixed T the limsup/liminf ratio is bounded by exp(O_q(1/((M_T+1)log(M_T+2)))). Letting T grow forces that ratio to be one. The limit is C(f). Applying the same estimate to the limit at the moving cut T=floor(k/2) proves the stated rate. This identifies the persistent multiplicative contribution of the prefix without substituting the infinite product at the starting size.
