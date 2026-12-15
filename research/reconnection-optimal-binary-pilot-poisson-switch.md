# The optimal one-bit pilot changes its question once

In the [adaptive seen-set critical experiment](https://github.com/eliottcassidy2000/math/blob/4cef09ddc5fa4893b0e0b4e3af4287a530514a91/research/reconnection-adaptive-seen-set-critical-tv_20261215.md), use the same raw prefix but allow a more general binary question: "Was this label seen at least h times in the prefix?" For q uniform labels, k=q-2, prefix fraction lambda in (0,1), and A/q^(3/2) -> a>0, let P be Poisson(lambda), u_h=P(P>=h), p_j=P(P=j). Then the limiting score variance for this observer is
`v_h = [lambda²/2 + (1-lambda) g_h(lambda)]/a²,`
where `g_h(lambda)=(lambda*p_(h-1))²/[u_h*(1-u_h)]`.
The full observed TV tends to 2 Phi(sqrt(v_h)/2)-1. In this fixed-after-pilot class the best binary question is h=1 until lambda=0.773580701... and h=2 afterwards. They tie at the threshold. The fraction of full Gaussian variance is 0.933414535... at lambda=0.9 for h=2 versus 0.920989075... for h=1.

## Reduction and asymptotics
Given named pilot counts n_i, a cell of raw mass u has occupancy share M/q, where M=sum of n_i over its labels. Under the calibrated null its tail has Bernoulli parameter u; under reinforcement its exact two-color urn starts at b=u+q(M/q-(n/q)u)/(A+n). The empirical distribution of pilot occupancies converges in probability to Poisson(lambda), by multinomial occupancy moments and concentration; at a fixed h the cell mass tends to u_h and M/q-(n/q)u tends to Cov(P,1_{P>=h})=lambda*p_(h-1). The two-color-to-shifted-iid TV bound and conditional CLT in the cited proof apply unchanged. The independent prefix variance is lambda²/(2a²), and the tail variance is as displayed.

For finite pilot data, maximizing the conditional information about the shift is exactly maximizing the variance explained by two groups of the scalar occupancies n_i with equal weights. A one-dimensional two-centroid optimum is a threshold. This follows by assigning every occupancy to the nearer centroid, then recomputing centroids; tied occupancies can go together. Passing to the Poisson limit gives the same optimum over thresholds: the explained variance for thresholds tending to infinity tends to zero in probability, by a uniform empirical third-moment bound and Cauchy–Schwarz. In more detail for a rare cell E, its explained variance is at most E[(P-lambda)^2 1_E]/(1-P(E)), with the same empirical inequality, so large thresholds are negligible. The theorem prices questions chosen after the pilot and then held fixed, not online changes based on later replies.

## Exact threshold comparison
Since u_h/u_(h+1)=1+p_h/u_(h+1)<=1+(h+1)/lambda, the ratio g_(h+1)/g_h is at most (lambda²+lambda(h+1))/h², with strictness from (1-u_h)/(1-u_(h+1))<1. This is <=1 for h>=2 and lambda<=1. Only h=1 and h=2 can be optimal. The sign of g_2-g_1 is the sign of
`lambda(1+lambda)-(1+lambda-lambda²)(exp(lambda)-1)`.
After division by lambda² this is -1/2 plus a power series with strictly positive coefficients (the coefficient before division at degree n>=3 is (n²-2n-1)/n!). It therefore has exactly one root on (0,1), since its limiting sign at zero is negative and its value at one is 3-e>0.
