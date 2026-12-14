# Near-full-mark transitions are uniform over a growing residual CRT core

Extend [the mask-free near-full-mark crossover](https://github.com/eliottcassidy2000/math/commit/14497d110b91cefdd5789a4144370da398d718b9) to the [finite-core marked lattice](https://github.com/eliottcassidy2000/math/commit/048a6856afac663b0c3cdfd0186bf66c859b7d36), even along changing squarefree cores W. Suppose the entire physical wheel period aW tends to zero. Put P=phi_Euler(W)/W, b=a/P, and
     
    w = exp(−2 pi²/(aW)²) / phi_Euler(W).

Independently delete each eligible lattice site with probability e->0 and normalize by the surviving intensity. The earlier three regimes remain valid with a replaced by the *effective eligible spacing b* and w replaced by the expression above:
     
    e/w -> c:       TV/w -> (c + integral_0^1 |c+2 cos(2pi u)| du)/2;
    w << e << b:    TV ~ e;
    e/b -> t > 0:   TV/b -> t F_Poisson(t);
    e/b -> infinity: TV ~ sqrt(be)/(2 pi^(3/4)).

It is possible for w and b to have different interpretations, but always w/b=exp(−2pi²/(aW)²)/(aW)->0. The TV here is the limiting Bernoulli lattice profile with a uniform physical phase, not an estimate on finite Granville endpoints or prime gaps.

## Why this remains uniform as the core grows

The wrapped full-core mean has normalized Fourier coefficients c_W(k)/phi_Euler(W) times exp(−2pi² k²/(aW)²), where c_W is the Ramanujan sum. For squarefree W, c_W(1)=mu(W) is plus or minus one and |c_W(k)|<=gcd(W,k)<=|k|, by the product formula over the primes. Thus all higher modes are o(w) uniformly in W, with leading term plus or minus 2w cos; uniform phase makes the sign irrelevant. No factor depending on the size of the core remains in the relative error.

A full physical period contains exactly phi_Euler(W) sites and has length aW. On any fixed interval the count is (length/b)+O(phi_Euler(W)), uniformly in phase; the relative endpoint error is governed by aW. The b-renormalized eligible lattice approaches Lebesgue measure in bounded windows; Gaussian weighted Riemann sums and their squared versions converge by the same block bound (and uniform integrable tails). If e/b->t, independent deletions give a Poisson limit by elementary binomial rare-event convergence on disjoint intervals, since the expected count error O(e phi_Euler(W))=O((e/b)aW) tends to zero. If e/b->infinity, centering and variance give the same Lindeberg check as the mask-free proof. If e≪b, the probability of any deletion in a compact window is O(e/b), and tail mass is controlled by its mean. Apply the same clipping identity to the deterministic harmonic plus rare deletions. This recovers each displayed regime without assuming that the eligible sites are evenly spaced.
