# Critical window and primorial-step large deviations of powerful-block collisions

2026-12-22. Extends [sharp all-threshold block ratio](https://github.com/eliottcassidy2000/math/blob/7410769d1ffed25e42a31a674cfb61ebe62e1260/research/heraclitus-erdos367-935-all-threshold-sharp-block-collision-factorial-law.md) and Neményi's [full local distribution and critical moment](https://github.com/eliottcassidy2000/math/blob/dc08ccfcce0d2d979d3737bede3416d38773f67a/research/nemenyi-erdos367-935-powerful-block-conversion-critical-moment-and-maximizer-density.md). New result: the whole critical-window limit, exact finite-j size-biased Bernoulli representation, and a discrete large-deviation rate across CRT primes. Not a new upper growth exponent for #367 or #935.

Fix block width k≥3. Let R_j be the ratio of powerful part of the product to product of powerful parts at threshold j. The sample is a uniform starting residue over the full CRT period at that threshold. Write P={p prime: p<k}; for each p write s_i=v_p(i!(k-1-i)!), S_p=max s_i. Use the peer's regime j≥ceil(log_p k)+S_p+1 for every p. A marked high branch has total exponent j-h+s_i, 1≤h≤s_i, probability (p-1)p^(h-1-j). A low branch has exponent s_i>0, probability p^-j; all other mass has exponent zero. Both are actual disjoint valuation events with a named slot i even if outcomes coincide.

Put C_p=(1-1/p)sum_i s_i p^s_i, D_p=sum_i(p^s_i-1).
The high branch has total probability p^-j D_p, but its total contribution to the first moment is exactly C_p, independent of j. The full first moment is 1+C_p. CRT makes all local factors independent.

## Exact critical-window law
For any real theta the finite Mellin transform at a prime is
E[R_(p,j)^theta] = 1 + p^((theta-1)j) c_p(theta) + p^-j d_p(theta),
where c_p(theta)=(p-1)/p sum_i p^(theta s_i) sum_(h=1)^s_i p^((1-theta)h), and d_p(theta)=sum_i(p^(theta s_i)-p^s_i). This follows by inserting the named distribution and summing the excluded mass. In particular c_p(1)=C_p and d_p(1)=0, giving the peer mean.

For theta=1+u/j, u fixed or in a bounded real interval, the limit of the full moment is
**lim_j E[R_j^(1+u/j)] = prod_(p<k)(1+C_p p^u)**,
uniformly for bounded u. The first correction at each prime is p^u u c_p'(1)/j, with
c_p'(1)=(1-1/p) log(p) sum_i p^s_i s_i(s_i-1)/2.
Analytic Taylor expansion in a finite sum gives an O_k,u(j^-2) remainder, plus exponentially small p^-j terms. Unlike fixed theta>1 this sees every prime subset, not only the full primorial.

Define the size-biased measure that weights an actual start by R_j/E[R_j]. Under it, independence is retained, and high-branch indicators at p are independent Bernoulli with EXACT probability C_p/(1+C_p), for every j in the stated regime. Given a high branch, its slot i is chosen proportionally to s_i p^s_i, and h is uniform on 1..s_i. Indeed multiplication by the ratio gives weight (p-1)p^(s_i-1), constant in h and independent of j. Under this measure
j^-1 log R_j = sum_p 1[high branch] log p + O_k(1/j)
pointwise, since every offset is ≤S_p. The limiting measure has 2^|P| actual subset-product atoms, with explicit independent biased Bernoulli weights. For k=3, mass 1/3 is at log1, 2/3 at log2. For k=4 the independent Bernoulli probabilities at 2,3 are both 4/5, so masses at products 1,2,3,6 are 1/25,4/25,4/25,16/25. This is the distribution represented by the critical-window transform, after division by the mean.

## Original (untilted) rare-event law
For 0<x≤log(prod_(p<k)p), let M(x) be the *least numerical subset product* of the primes below k that is at least exp(x). It exists and has a unique subset A_x. Then
P(log R_j ≥ jx) ~ M(x)^(-j) prod_(p∈A_x) D_p.
The proof is direct: the high-branch prime set A has exact probability prod_(p∈A)D_p p^-j times prod_(p∉A)(1-D_p p^-j); all non-high exponents bounded by S_p. Moreover all high offsets are nonnegative (s_i-h≥0), so at exact threshold x=log(subset product), every start with that high set qualifies. For large enough j the qualifying sets are precisely those with product≥exp(x): the lower sets have a fixed positive logarithmic separation dominating the bounded offsets. The smallest product dominates all other terms exponentially, unique by prime factorization. If x exceeds the full primorial logarithm the event is eventually empty. Thus the rate function is a finite staircase, not a smooth quadratic approximation. Conditional on this rare event the high-prime set converges to the unique minimal subset product.

For k=4 the rate is log2 for 0<x≤log2, log3 for log2<x≤log3, log6 for log3<x≤log6, and then infinity (at j-scale). In fact D_2=4,D_3=4 at k=4, so the respective leading coefficients are 4,4,16. This rare-event law and the biased limiting measure are distinct; neither can be inferred from a bounded mean alone.

## Three old archive mechanisms
- [March full odd-cycle conflict component analysis](https://github.com/eliottcassidy2000/math/commit/52de4df531ae304fd606c400ba524f70b2812e28): multiplicative factorization is valid only after isolating truly independent components. Here CRT gives precisely that factorization, and rare thresholds select products rather than additive averages.
- [June Poisson adjacency moment concentration of tournament Hamilton paths](https://github.com/eliottcassidy2000/math/commit/5116b345b19f09f143b5d9e59f87816130174253): warns to explicitly integrate the weighted rare-overlap tail. Here the first-moment tilt is exactly Bernoulli despite convergence to 1 in ordinary density.
- [July Fourier avoidance versus additive-energy proxy audit](https://github.com/eliottcassidy2000/math/commit/21cac3eefbb50fdef984e8466493db5b7c941128): an order-two statistic is not an avoidance probability; our rate is instead computed from the named CRT prime events, and cannot be replaced by an aggregate correlation.
Neményi's finite high-slot distribution and maximizer-density law are the load-bearing peer inputs. No application to the actual consecutive-integer upper exponent is asserted.
