# Supercritical tournament spine extreme-value law

Circular pass 076 (000034 manifest only; independent random combinatorial structures, source methods excluded).

For the [weighted self-converse carousel grammar](https://github.com/eliottcassidy2000/math/commit/2750c4ab50fe0a3bb22db6ecdb4595b49226a1ce) fix a>tau². With S=H/(1+H), C=H/(1-aH), D=S+C and B=1/(1-D), let r<rho be the simple-pole radius D(r)=1, mu=rD_z'(r), beta=r/rho<1. Notice a*tau can exceed 1, so the ordinary singularity of D is not always rho. Rather than accidentally extending the previous square-root argument beyond its domain, separate three cases:

* a*tau<1: D has square-root singularity at rho. Boltzmann token size J has Pr(J=j)~K beta^j j^-3/2 with K=b D_H'(tau)/(2sqrt(pi)).
* a*tau=1: C=H/(1-aH) has inverse-square-root singularity at rho. Pr(J=j)~K beta^j j^-1/2, K=tau/(a b sqrt(pi)).
* a*tau>1: C has a simple pole at R with H(R)=1/a, r<R<rho, Pr(J=j)~K beta_1^j, beta_1=r/R, K=H(R)/(a R H_z'(R)). Positivity and aperiodicity exclude competing singularities; S has larger radius.

In all three cases write q=beta or beta_1, gamma=3/2,1/2,0 respectively and K as above. Let t_k=Pr(J>k)~K q^(k+1) k^-gamma/(1-q). The maximum nonterminal token size M_m under exact total half-size m satisfies
Pr(M_m<=k_m) -> exp(-lambda)
on any integer sequence k_m with (m/mu)t_(k_m)->lambda in [0,infinity). If this scaled tail tends to infinity, the probability tends to zero. The number of tokens exceeding k_m converges to Poisson(lambda) in the finite-lambda regime. This applies to both odd and even grammars. The even terminal size is tight, so including it in the maximum changes the law by o(1).

Proof: rescale coefficients by r^n. Then b_n=[z^n]B(rz)=1/mu+O(c^n) for c<1, since there is a simple dominant pole at 1 and an analytic continuation of the generating function to a larger disk minus that pole. For h fixed, b_n^(h)=[z^n]B(rz)^h~n^(h-1)/(mu^h(h-1)!) and is bounded by constant*(n+1)^(h-1). The same asymptotics with an additional factor S(rz) multiply by S(r); this follows by convolution with an exponentially decaying summable sequence. Mark each token of size >k: denominator is 1-D(rz)-(u-1)E_k(z) with E_k(z)=sum_(j>k)Pr(J=j)z^j. The ell-th factorial moment numerator is ell! [z^m] E_k^ell B^(ell+1), with the S factor in even size. Dividing by the denominator coefficient gives asymptotically (m t_k/mu)^ell provided k=O(log m) and k->infinity: the ell independent tail-conditioned sizes have sum O_P(k+1) by their geometric tail, hence o_P(m); the above uniform coefficient bound justifies dominated convergence. Thus all factorial moments converge to Poisson's and imply distributional convergence. For lambda=0 without a restriction on k, the uniform bound gives E[count]=O(m t_k)->0. For lambda=infinity with k->infinity, the first two factorial moments imply relative variance o(1), so no-exceedance probability tends to zero. If k is bounded use the same reasoning for a fixed cutoff (tail-conditioned mean finite). For even size terminal, its marginal weight is proportional to S_j r^j b_(m-j) and converges in TV to its Boltzmann law by the same pointwise normalization argument, so the maximum assertion transfers.

Let alpha=log(1/q)>0, and let x_m solve
alpha x_m + gamma log x_m = log m + log(K q/(mu(1-q))).
Then x_m=(log m - gamma log log m + gamma log alpha + log(K q/(mu(1-q))))/alpha+o(1).
For any fixed integer j, along subsequences on which frac(x_m)->theta,
Pr(M_m-floor(x_m)<=j) -> exp(-exp(alpha(theta-j))).
In particular no naive continuous Gumbel law without lattice phase adjustment. A second phase transition at a=1/tau changes the logarithmic correction from -3/2 to -1/2 and then to zero, although the central spine has already been linear throughout. It is due to the arity pole overtaking the ordinary off-spine singularity, not a new transition of the total object count.

Archive connections: [profinite anchor collision Hölder ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-profinite-collision-holder-ladder.md) separates a geometry's tail exponent from its mass; [cap-three dyadic delay](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) keeps integer phase at the boundary rather than a continuous envelope; [rooted-size-change](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) distinguishes missing fiber marks from raw orbit counts. This is exact conditional-on-size extreme value theory for the restricted tournament grammar, not an assertion about unrestricted tournament isomorphism or primes.
