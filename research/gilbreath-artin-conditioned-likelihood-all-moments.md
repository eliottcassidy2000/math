# All fixed moments of the fully screened non-Artin likelihood

The [conditioned low-clock theorem](https://github.com/eliottcassidy2000/math/commit/cea35e2abed92bd022f98c196dd7824440ed95be) gives uniform character/zero-residue tests through any fixed polylogarithmic modulus, and the [high-clock estimate](https://github.com/eliottcassidy2000/math/commit/1c80f0670125a98325eb43f384e8ce05723dcc6a) gives convergence in probability of the non-Artin log tail above a polylogarithmic cutoff under the Hooley hypothesis. Together with a high-moment bridge, these give **every fixed real moment**, not just the distribution.

For a uniformly sampled fully Artin-admissible two-tail shape let L_k denote the product of its non-Artin clock factors R_p (as normalized relative to the old prefix). Let L be the independent fixed-clock product. Under the same Hooley GRH hypothesis, for each fixed real s,
```
                E[L_k^s] -> E[L^s] = product_(p non-Artin, odd) E[R_p^s].
```
In particular the mean tends to one. This is a moment law for these normalized local weights, not prime-tuple occurrence or a full singular-series conjecture including the unscreened Artin factors.

## Tiny clocks: use the whole character algebra only here

Put Y=log log k and W=(log k)^4. At a non-Artin p, |R_p−1|<=C/p and R_p>0. In the local basis (zero-residue test and multiplicative characters extended by zero), R_p−1 has coefficient l¹ norm O(1/p), as in the low-clock proof. The basis is closed under multiplication with norm at most one on generators. For each fixed real s use the binomial series at sufficiently large p, so R_p^s has norm <=1+O_s(1/p). The finite small primes are positive and their finite expansions cause only a constant factor. Thus the product over p<=Y has total coefficient norm (log Y)^O_s(1). Its joint modulus is at most exp(O(Y)), a fixed power of log k. The quantitative conditioned estimate changes its expectation from the independent one by o(1), even after summing the coefficients. The independent factor moments converge, since E(R_p−1)=0 and each E R_p^s=1+O_s(p^(-2)).

## Bridge I: from log log k to a power of log k

For any fixed integer m, expand the 2m-th moment of the sum of (R_p−1) over Y<p<=W. For products of up to 2m clocks the modulus is still a fixed power of log k; the character-based conditioned estimate applies to the product with coefficient norm O_m(product p^(-multiplicity)). Under the uniform CRT comparison a singleton clock contribution is zero. The tuples without singletons cost O_m(Y^(-m)), because sum_(p>Y) p^(-j) << Y^(1−j) for j>=2. The total conditioned comparison error is O_m((log k)^(-c)(log log W)^(2m)) for an absolute c>0. The log differs from R−1 by a deterministic O(1/Y) in this sum.

The full product over p<=W and its reciprocal are pointwise bounded by a fixed power of log W, hence a fixed power of log log k. On the event that the bridge log is larger than any fixed epsilon, take m bigger than that power (for the given s), making the product-weighted exceptional contribution o(1). On the complementary event its contribution differs from 1 by at most exp(|s|epsilon)−1. Because the small product moments are bounded, first k→infinity and then epsilon→0 shows that adding all clocks through W preserves every fixed moment limit.

## Bridge II: from a power of log k to k^eta

Take T=k^eta, with eta small depending on a later fixed moment order m. For W<p<=T and the raw unscreened quadratic window, the standard geometric residue error modulo d is O(d/k): average first over the long terminal slices then over the monotone penultimate weights. Use the same 2m-th moment expansion. For a clock tuple with distinct-prime product d, the product of sup bounds times O(d/k) is O_m(1/k), even if some clocks repeat. The total error is O_m(T^(2m)/k), and the uniform non-singleton term costs O_m(W^(-m)). Conditioning on admissibility loses at most O((log k)^2), by the unconditional shape lower bound. The deterministic log Taylor error is O(1/W).

Now products and reciprocals through T have pointwise size at most a fixed power of log k. Choose m sufficiently large relative to |s|, and then eta<1/(4m). The (log k)^(-4m+2) term and the polynomially small residue error beat this pointwise bound on the exceptional event. As before, the moments through W pass unchanged to the products through T. The same reasoning provides uniformly bounded moments at any other fixed exponent needed below, by decreasing eta when necessary.

## Macroscopic clocks: bounded tails plus convergence in probability

For any fixed eta>0 the non-Artin product over p>T and its reciprocal are bounded by constants depending on eta, uniformly in k and in the shape. Indeed p up to k³ contribute at most C sum_(k^eta<p<=k³)1/p = O_eta(1) to the absolute log. Beyond k³, if neither new offset hits an old power and they are distinct, log R_p is O(k/p²), since the old prefix contains at most k classes. Otherwise p divides an edited-offset difference or a difference with one of the O(k) old offsets. These differences are nonzero for the actual two-gap window; the sum of their logarithmic magnitudes is O(k²), so their contribution above k³ is O(k²/(k³ log k)). This is a deterministic bound. The log beyond T tends to zero in probability by the cited high-wheel tail, together with Bridge II. Therefore its powered product tends to one in every fixed L^q by boundedness. Hölder's inequality and the bounded higher moments of the product through T transfer the moment limit to the full likelihood. No exchange between a successively enlarged fixed wheel and an uncontrolled growing tail is needed.
