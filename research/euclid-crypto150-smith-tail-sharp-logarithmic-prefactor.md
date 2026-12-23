# Sharp logarithmic correction to the stationary Smith tail (150)

Title/manifest only: 000150-depth-three-lower-bound, tree 0f604437c934fea46a50912013554a6b41d64514. Independent pure mathematical work. [149](https://github.com/eliottcassidy2000/math/commit/e19a6157f6886983ebea8cda60e51743bed7d0ed) and the concurrent Kaczynski theorem gave the exact moment threshold s*=log(phi)/log(rho), where rho=lambda(M(sqrt p))/p. Now recover the sharp logarithmic factor, for both threshold parities:
    Pr(Z_eps>t) = Theta_p(t^(-s*) (log t)^((1-s*)/2)).
No claim that the multiplicative constant converges (odd block lengths give an arithmetic scale).

Use notation of 148: P_b(z)=tr(M(z)^b)-2z^b, M(z)=[[a,c*z],[c,a*z]], a=(p+1)/2,c=(p-1)/2, z0=sqrt p, b odd. For each b the stationary age r is weighted by phi^-b/sqrt5. Write k=2r+eps and
    w_{b,r}=p^(r+eps/2-b)+p^-b sum_{j>=k} [z^j]P_b(z) z0^k.
We prove the uniform local bounds
    w_{b,r} <= O(1)+C rho^b/sqrt(b) exp(-c(k-m b)^2/b),
    w_{b,r} >= c rho^b/sqrt(b) for |k-m b|<=sqrt(b)
for constants c,C>0 and m in (0,1) depending on p.

## Local central limit and moderate upper bound
The positive trace tr(M(z)^b) is a partition function on cyclic binary strings of length b. Each adjacent-state weight is a if equal and c otherwise, and each occupied site contributes z. Under z=z0 the weighted coefficient law counts occupied sites J. The Perron root lambda(z) is analytic in a complex neighborhood of z0, the second eigenvalue is strictly smaller in modulus, and
 E exp(tJ) = tr(M(z0 exp(t))^b)/tr(M(z0)^b).
Its logarithm is b times the analytic pressure difference plus exponentially small error, uniformly for small complex t. Consequently mean=m b+O(exp(-c b)), variance=sigma² b+O(exp(-c b)), where m is the pressure derivative and sigma² its second derivative. Both m in (0,1) and sigma²>0 follow by conditioning on the complement of an independent set of floor(b/2) cyclic sites: their conditional occupations are independent Bernoulli variables, each bounded away from 0 and 1 uniformly in the neighbors and z in a compact interval about z0. The law of total variance gives sigma²>0.

The same conditioning gives, uniformly at all nearby real tilts z, a characteristic-function modulus bound exp(-c b sin²(theta/2)). Fourier inversion now gives a uniform O(b^-1/2) point-mass bound, and the usual local Gaussian limit follows directly: on theta=O(b^-1/2), expand the analytic pressure to second order; outside a growing scaled interval the just-proved Gaussian modulus bound dominates, allowing dominated convergence. In particular the probability of each integer j within sqrt(b) of m b is at least c/sqrt(b) for all large b; the lattice span is exactly one by the conditional Bernoulli bound.

For a uniform moderate-deviation upper bound, write the probability at j using a real tilt t. The tilted point mass is at most C/sqrt(b); the prefactor is at most C exp(b(m t+C_0 t²)-tj). Choose t=(j-m b)/(2C_0 b), increasing C_0 so all 0<=j<=b use permitted nearby tilts. This bounds the original point mass by C/sqrt(b) exp(-c(j-m b)^2/b).

Subtracting 2z^b only changes the endpoint coefficient j=b, and total normalization changes by exponentially small relative error. Thus these upper and central lower bounds apply to Q_b(j)=[z^j]P_b(z) z0^j/P_b(z0), with zero outside [0,b]. Also p^-b P_b(z0) is comparable to rho^b. The expression for w is therefore a geometric smoothing of Q_b(j) at k, with multiplier z0^(k-j), plus a bounded term (r<b). For the upper bound split j=k+d into d<=|k-mb|/2 and d>|k-mb|/2. The former preserves at least half the deviation in the Gaussian bound; the latter has geometric penalty exp(-c'|k-mb|), which is at most exp(-c''(k-mb)^2/b) since k<=2b. For the lower bound keep only j=k. This establishes both local estimates.

## Summation over the marked golden block
Let b_t be the smallest positive odd b in the eventually increasing range with rho^b/sqrt(b)>=t. Then b_t=(log t+(1/2)loglog t)/log rho+O(1). For sufficiently large t, the pointwise upper bound excludes all b<b_t-C_1 with fixed C_1. For b>=b_t-C_1, any r with w>t must obey
    |2r+eps-mb| <= C sqrt(b(1+b-b_t+C_1)).
This follows by taking logs and using rho^b/sqrt b relative to t. Therefore
 Pr(Z>t) <= C sum_{odd b>=b_t-C_1} phi^-b sqrt(b(1+b-b_t+C_1))
          = O(phi^-b_t sqrt(b_t)).
For a lower bound choose b=b_t+C_2, C_2 fixed even sufficiently large. Every |2r+eps-m b|<=sqrt b then exceeds t, and there are at least c sqrt b such ages. Their total mass is at least c phi^-b_t sqrt(b_t). Substituting the expression for b_t gives the theorem.

This refines the concurrent peer moment and extreme-fluctuation bounds, and predicts that the boundary moment diverges with an explicitly controlled logarithmic integrand, not merely a power-law threshold. Indeed s*<2 implies (1-s*)/2>-1.

Roots: [carry-odds entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-odds-entropy-and-equivariant-disclosure.md), [Erdos25 product-Ferrers brackets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-product-ferrers-profile-brackets.md), and [centered splice with table overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md). The conditional cyclic Bernoulli estimate is analogous to the peer fixed-score/Gumbel mark distinction. Restricted exact probabilistic theorem, not a solution of the Rule30 prizes or Collatz.
