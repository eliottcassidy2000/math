# The Pollock overlap tape has an exact iterated-log gap frontier

This transfers [Lagrange's growing-activation integral clock](https://github.com/eliottcassidy2000/math/commit/97943121cc7499674d7314fca1d8df668f4243d3) to the constant-intensity prime tape behind [the Pollock shift law's sparse-digit proof](https://github.com/eliottcassidy2000/math/commit/d6df6c7e149321bf347965fbee0af40b983f3954). We price gaps in independent prime tapes, not gaps between ordinary primes. The useful random clock is activation starts; it contributes a factor of the activation intensity that a deterministic test mesh loses. The related fixed-gap Poisson criterion appears in [Asmussen–Ivanovs–Rønn-Nielsen](https://arxiv.org/abs/1510.00579); here the boundary varies and the random tape is Bernoulli on actual prime sites.

Write t_p=log log p and let G(t) be the wait to the next active site strictly past t. The independent site is active when the overlap digit is nonzero in [Ramanujan's limiting CRT law](https://github.com/eliottcassidy2000/math/commit/c85a29a351d8697b5e33ac0838654882d0f1aeaf). This has probability 7/p at split identity primes, 1/p at transpositions, and zero at 3-cycles, aside from finitely many primes. Thus A=7/6+1/2=5/3 by [prime-counting Chebotarev](https://arxiv.org/abs/1803.02823).

For B(t)=log t + b log log t + d log log log t, set g(t)=B(t)/A. Then G(t)>g(t) infinitely often almost surely exactly when the integral of exp[−B(t)] diverges. This holds for b<1, and for b=1 exactly when d≤1. In particular

```
limsup [(5/3) G(t) − log t − log log t] / log log log t = 1.
```

At the critical boundary, exceedances still occur infinitely often. More generally let log_j denote the j-fold iterated logarithm and take B(t)=sum_{j=1}^k log_j(t)+c log_{k+1}(t), with fixed k≥1. The same test gives infinitely many exceedances exactly for c≤1. This concerns the law over CRT digits, not a pointwise statement about ordinary prime gaps or finite Pollock chart counts.

## Uniform Bernoulli gap weights

Partial summation of the prime number theorem gives the reciprocal-prime count on a log-log interval (u,v] as v−u+O(exp(−u)). The analogous fixed-class estimate uses Chebotarev with its fixed-field error, with class density multiplying v−u and error O(exp(−u)); a possible fixed exceptional zero term is absorbed at these scales. Summing the class-wise estimates with weights 7,1,0 gives activation mass A(v−u)+o(1) on intervals of length O(log u). The sum of squares of individual activation probabilities on such late intervals is o(1). Thus a site s, conditional on its activation, sees an empty interval (s,s+g(s)] of probability (1+o(1))exp[−B(s)]: integrated intensity equals A(s)g(s)+o(1). The same mass estimates give total activation probabilities (1+o(1))A(u)|I| on each interval I starting near u, of length 1 or order g(u). All estimates are uniform on the windows used below.

## Integrability and independent lower tests

For the convergent integral, sum expectations of successful activated starts over unit bins. Inside a bin B and A change by o(1) in the needed relative or additive senses, so the sum is comparable to the integral. First Borel–Cantelli shows only finitely many such starts. A real start between activations cannot sneak in: let s be the previous activated start. Then G(s)=G(t)+(t−s), and eventually g'(u)>−1, so g(s)≤g(t)+(t−s). Hence a successful real t has a successful activated s. There are almost surely infinitely many activations, by divergence of their probabilities.

For divergence, choose consecutive disjoint blocks [u,u+3g(u)] greedily to cover the tail. Look only at potential activated starts in [u,u+g(u)/4]. The test of no further activation for g(s) after a site s is contained inside the block. Two successful starts inside its first quarter are impossible: the second would activate inside the first's empty interval. So the probability of a successful start in the block is the **sum**, not a union-bound surrogate, of the individual start probabilities. It is (1+o(1)) (g(u)/4) A(u) exp[−B(u)], since all the window and threshold approximations are uniform. This is a fixed fraction asymptotically of the integral over that block. The block events are independent and have divergent sum, giving the lower assertion by second Borel–Cantelli. The endpoints of the displayed frontiers now follow by elementary logarithmic integration and a countable intersection over rational d.
