# A short unmarked endpoint has a Poisson–Gamma law for a typical exposed wheel unit

**Independent growing-wheel retention only.** This is a conditional-on-the-start result (in probability over its wheel class), not just a mixture over start locations. It complements [Hadamard's fully marked short-step law](https://github.com/eliottcassidy2000/math/commit/f0397a2b203f4963699e117164591ee870059dcd) and [Euler's Bernoulli-polynomial wrapped-Gamma expansion](https://github.com/eliottcassidy2000/abstract-structures/commit/cf8d1c35f554601edbfc9311ce1bdf1ed02f89d6). Dropping the mark changes both the critical scale and the shape of the curve.

## Model and result

Work in odd-index coordinates, so j means a physical advance of 2j. Let W be a squarefree product of odd primes, let P=phi(W)/W→0, and choose the starting wheel class U uniformly among the units mod W. The positive index j is eligible iff U+j is a unit. Independently retain each eligible site with probability p→0. Let J_r be the position of the r-th further retained site, with r fixed. Write L=1/(pP), and take powers of two m with mp→lambda in (0,infinity). Assume p^(-1) grows faster than any fixed power of 1/P, as it does in the dyadic Granville model.

If A is a uniform residue mod m independent of U, set
```
        Z_(r,U)(A) = m P(J_r mod m=A | U).
```
For a typical exposed U, the empirical distribution over residues A of these likelihoods converges weakly in probability to
```
        Z_r = lambda sum_(t in Pi) f_r(t),
        f_r(t) = t^(r−1) exp(−t)/Gamma(r)  (t>0),
```
where Pi is a Poisson process on the positive real line with rate 1/lambda. In particular the conditional residue TV tends in probability to F_r(lambda)=E|Z_r−1|/2. For any fixed finite collection of r, the likelihoods converge jointly using the **same** Poisson cloud. The covariance of the limiting likelihoods is
```
        Cov(Z_r,Z_s) = lambda Gamma(r+s−1)/(2^(r+s−1) Gamma(r) Gamma(s)).
```
The fully marked wrapped-Gamma law uses an orderly progression of survivor indices. In this unmarked law eligible indices themselves have a random profile across a typical exposed start's residue classes; replacing them by a spaced lattice misses the effect.

## 1. The exposed start still has the Gamma envelope in physical coordinates

Let C_U(x) count the eligible j in (0,x]. For every fixed T, p C_U(tL)→t uniformly on [0,T] in probability over U. To see this, use the first and second factorial moments of broad windows, treating the allowed start as an additional fixed offset 0. For k distinct positive offsets, after dividing out the probability P that U is a unit, their joint probability is P^k times the normalized product
```
        prod_(q|W) (1−nu_q/q)/(1−1/q)^(k+1),
        nu_q = number of distinct classes of 0,j_1,...,j_k mod q.
```
Truncate at y=c log L for small constant c. The small-prime modulus is at most L^(1/4), so averaging each j_i over any interval of length comparable to L gives the uniform CRT product with mean one. The product above y differs uniformly from one for distinct positive offsets: a collision prime divides one of the nonzero differences O(L), and the sum of reciprocal collision primes >y is O_k(log L/(y log y))=o(1). Noncollisions contribute O_k(1/y). Coincident offsets discarded in the small-prime average cost at most O_k((log y)^(k+1)/L). This proves the first two moments and the concentration at each fixed t, since PL=1/p→infinity. Monotonicity then gives compact-uniform-in-t convergence by a fixed grid.

Given U, the exact mass at eligible j is p times the Binomial(C_U(j−1),p) probability of r−1. The law of small numbers, uniform for Poisson mean in [0,T+1], now gives
```
        P(J_r=j | U) = p [ f_r(j/L) + o_P(1) ]
```
on the eligible central sites. The uniform error sums to o_P(1) on (0,TL] because their number times p is tight. The exact probability of reaching the r-th success outside this window converges in probability to the Gamma tail, so we can subsequently send T to infinity. No assertion uniform in all starting wheel units is needed or made.

## 2. Two independently sampled residue fibers decorrelate over the exposed unit

Put H=L/m; then H is comparable to 1/P, H→infinity, and m grows faster than every fixed power of H. In a uniform residue A, the positions j=A+mh, on division by L, differ from h/H by at most 1/H. For bounded nontrivial intervals of t, the h-ranges consequently have lengths comparable to H. Consider jointly two independent uniform residues A and B **using the same U**. The eligible clouds in the two fibers converge jointly to independent Poisson processes of rate 1/lambda; the independence is what will yield concentration rather than merely a marginal law.

Here are the mixed factorial moments. For fixed k specified offsets from the two fibers, use the preceding normalized CRT product with root 0. For primes at most y=c log H the CRT modulus is at most H^(1/4); independent h choices are asymptotically uniform there, even conditional on A and B, because m is coprime to the wheel. The normalized expected factor is one (condition on U being a unit, then each offset is uniform). With A≠B the two fibers do not intersect; discarding a=b entirely is legitimate for distributional convergence, and its total contribution to any fixed factorial moment is O_k(H^k/m)=o(1) even before eligibility. Repeated h choices within one fiber are excluded in the factorial moment; removing them from the truncated CRT average costs O_k((log y)^(k+1)/H). The same-fiber differences have form m(h_i−h_j), so their odd collision primes >y have total reciprocal O_k(log H/(y log y)) uniformly. The product of these factors can be pulled out with relative error o(1), without multiplying that error by the worst small-prime factor.

The remaining collision pairs are with the root, or between two distinct residue fibers. Their differences D have the form A+mh, B+mh, or A−B+mh, all bounded in magnitude by O(L), and are nonzero in the factorial sum. For each squarefree d, conditioning on B if necessary gives P(d|D)≤1/d+1/m (up to a factor 1+o(1) if conditioned on A≠B; one can equivalently bound on the event while using the unconditioned average). Expand the majorant prod_(q>y,q|D)(1+C/q). Its mean minus one is
```
        O_C(1/y + (log L)^C/m),
```
since the first reciprocal sums are bounded by prod_(q>y)(1+C/q²)−1, and the 1/m error uses sum_(d≤O(L)) C^omega(d)/d ≪_C (log L)^C. The same bound works at any fixed power of the majorant by increasing C. Hölder combines the finitely many root and cross pairs; the tail away from collisions also has log O_k(1/y). The truncated small-prime factor is at most O_k((log y)^(k+1)), so the expected remaining tail error, including this factor, is o(1). The h interval endpoints shifted by A/m or B/m affect at most O(1) positions; the same mixed factorial estimates on fixed compact intervals or a thin outer strip remove this shift, and the root 0 itself is never counted.

Thus the factorial moments are those of independent Poisson counts in both fibers and all prescribed disjoint intervals in each fiber: each interval's expected count is its length times HP→1/lambda. These moments determine the Poisson laws. This two-fiber calculation uses both the Palm root and the same hidden wheel phase. Treating one randomly chosen fiber as optically typical without the second calculation would not prove the result.

## 3. From two fibers to a typical conditional TV

For a fixed compact t-window and any bounded continuous test of the weighted likelihood vector, its expectation over the residue A and exposed class U converges by the one-fiber result. The second moment of the average over A is the two-fiber expectation, which converges to the square of that limiting mean. Hence the average converges in L2 over U. The Gamma approximation in step 1 gives negligible average error over residues, and the tails have mean Gamma tail in probability for the original vector and in expectation for the Poisson vector. Remove the truncation. For TV take the bounded continuous test min(1,z) and use mean-one likelihoods. This proves the claimed typical-exposed-start limit, not an annealed assertion obtained by averaging the endpoint probabilities first.

In the actual *random* [Granville construction](https://arxiv.org/html/2612.17568v1), freeze the wheel in the interior of an original dyadic block and expose a start chosen uniformly from one period of eligible sites. Conditioning that site to be retained leaves the future choices independent. The allowed phase is uniform, the log varies negligibly over that period and the O(log x) observation window, and the varying Bernoulli probabilities can be coupled to the frozen p in each fixed central window at o(1) cost. The joint scale assumption holds because P is of order 1/log log x and p is of order 1/(P log x). The modulus in physical integer coordinates is 2m, so its critical scale is 2/p = P log x. This is a different short-step scale from the rank-n Gaussian endpoint and does not give a law for an adversarially specified phase, a specifically imposed exceptional phase near a block boundary, or any actual prime.

## The two ends and the longer-rank connection

As lambda↓0, the Poisson-integral CLT and its second moment give
```
        F_r(lambda) ~ sqrt(lambda integral f_r(t)^2 dt/(2 pi)).
```
Thus the unmarked curve already has a square-root dense end for one success, unlike the polynomial wrapped-Gamma curve in the marked lattice spacing. As lambda↑infinity,
```
        1−F_r(lambda)
          = [log lambda+(r−1) log log lambda−log Gamma(r)+1+o(1)]/lambda .
```
Indeed the interval with f_r≥1/lambda has upper endpoint log lambda+(r−1)log log lambda−log Gamma(r)+o(1), with lower endpoint tending to zero. One arrival in it supplies full overlap. Outside it the expected Gaussian-replacement (here Gamma) weight is (1+o(1))/lambda by the Gamma tail; the lower suppressed tail contributes o(1/lambda). Truncating the overlap of outside weights differs from their sum in expectation by at most half its squared mean: for weights 0≤w_i≤1, the first Bonferroni bound on 1−prod(1−w_i) is sum w_i−sum_(i<j)w_i w_j, and this product expression is at most min(1,sum w_i). Independence of disjoint Poisson ranges controls overlap between the central and outside events. This gives the constant +1, not solely the central support length.

Finally take r→infinity *after* this fixed-r model limit and set lambda=ell sqrt(r). Under t=r+sqrt(r)u the Poisson rate becomes 1/ell and sqrt(r) f_r(r+sqrt(r)u)→phi(u) in L1. Thus these curves converge to the [Poisson–Gaussian transition](https://github.com/eliottcassidy2000/math/commit/8076e01db0e6f9079d3c96da69d887ad600c65) at parameter ell. This is a sequential-limit link, not a uniform theorem for growing r.

## Joint residue packets: an ordered Poisson integral, not a product of marginals

For k successive short steps, with fixed success counts r_1,...,r_k, record the k endpoint residues together (successive gap residues give the same TV by an invertible cumulative-sum change). At a typical exposed starting phase the joint likelihood under k uniform residues converges to
```
 Z = lambda^k sum [ prod_(i=1)^k f_(r_i)(t_i−t_(i−1)) ],
```
where the sum is over 0<t_1<...<t_k, t_i in the i-th independent rate-1/lambda Poisson cloud, and t_0=0. The limiting TV is E|Z−1|/2. The endpoint constraint is an ordered path across independent clouds, not a product of the single-endpoint likelihoods.

To prove it, the exact probability of a specified ordered tuple of eligible sites is p^k times the product of the k binomial interval point probabilities for r_i−1 successes. The compact-uniform conditional counts give the product of Gamma increment densities with an o_P(p^k) error. The total central error is o_P(1) since the number of central eligible k-tuples is O_P(p^(−k)). Repeating the mixed CRT argument for 2k sampled residues gives the joint clouds and the variance step for the empirical law over k-tuples of residues. That argument depended only on a fixed number of fibers, with distinct residues except on an O_k(1/m) event. The thin hyperplanes t_i=t_(i+1) have zero limiting probability for points from independent clouds, so the ordered domain causes no discontinuity in the limit. Tails are bounded by the Gamma tail for the last endpoint.

At the dense end lambda→0, put R_i=r_1+...+r_i. The joint TV is
```
  ~ sqrt(lambda sum_(i=1)^k integral f_(R_i)(t)^2 dt/(2 pi)).
```
Indeed expand each independent normalized Poisson measure as Lebesgue measure plus its compensated centered measure. The deterministic term is one, and the first-order terms are the independent centered integrals with weights f_(R_i), obtained by integrating all other positions. Terms of order at least two have total variance O(lambda²) by independence and the Poisson second-moment identity. All partial marginals are bounded Gamma-increment densities of total integral one and hence are square-integrable. The first-order terms jointly satisfy the Poisson CLT, and the variance bound justifies convergence of the rescaled first absolute moment.

At the sparse end lambda→infinity the joint overlap obeys
```
             1−TV ~ (k log lambda)^k / (k! lambda^k).
```
In increment variables s_i=t_i−t_(i−1), put g(s)=−sum log f_(r_i)(s_i), and let V(x) be the volume of the positive sublevel set g≤x. Then V(x)~x^k/k!: scaling by x, the logarithmic terms vanish on the simplex interior, and the bound f_(r_i)(s)≤C_delta exp(−(1−delta)s) puts the scaled region inside a simplex enlarged by an arbitrarily small factor. With X=k log lambda, the expected number of paths individually contributing at least one to Z is V(X)/lambda^k. Their second factorial moment is negligible: any two distinct paths use j≥k+1 distinct points, each in an interval of length O(X); by independent-cloud factorial moments their total is bounded by a finite sum of terms O((X/lambda)^j). Thus the probability of any such path gives the displayed leading lower bound. Subthreshold paths have total expected weight integral_(g>X) exp(−g) ds, which equals exp(−X) integral_0^infinity exp(−u)(V(X+u)−V(X))du by parts. This is o(exp(−X) X^k) from the volume asymptotic and dominated convergence. Adding them cannot change the leading overlap. This separates the sparse cost of a k-hop packet from k unrelated one-hop estimates.

## Transfer to the natural n-th exposed start of the random set

The special uniform-start experiment is not necessary. Let the start be the n-th retained integer G_n. Use the central interval of width T sigma_n around its deterministic inverse mean x_n and the [long-step local envelope](https://github.com/eliottcassidy2000/math/commit/8076e01db0e6f9079d3c96da69d887fdad600c65). In each encountered dyadic block divide the interval into complete wheel periods of length Q, discarding at most two partial periods. Each discarded period has mass O_T(Q/sigma_n)+o(1) since it has at most one full period's worth of eligible points; Q=x_n^{o(1)}. In the complete periods the Gaussian envelope varies by O_T(Q/sigma_n), and the local approximation has total L1 error o_T(1). Thus the starting wheel phase is asymptotically uniform among units after conditioning on the complete periods in this approximation, even if the central interval crosses a block boundary. Within distance (log x_n)^2 of such a boundary the start has probability o(1), by the pointwise local envelope (even bounding by all integer sites). The two nearby wheels differ by at most one prime of size tending to infinity, so the two keep scales agree to relative o(1). The odd index convention may replace U by U/2 mod the odd wheel, which preserves uniform units.

After observing G_n and all earlier choices, the future Bernoulli variables are still independent. For each fixed T' the next T' log x_n sites lie in that same block except on the negligible boundary event. At a typical wheel phase their eligible count is O_P(1/p_n), by step 1. All their keep probabilities differ from the frozen p_n by o(p_n), uniformly, so a Bernoulli coupling on that finite window has conditional error o_P(1). The small relative keep-scale difference across the two wheels is also covered by this argument. Taking T and then T' large transfers the quenched laws, including the ordered packets, in probability over the actual n-th exposed starting point of the **random** set. Thus mean centers near dyadic boundaries do not cause an exception, while a deliberately chosen atypical starting phase is still not covered.

## The actual two-sided cutoff in the short model

The profile asymptotics above take the critical-scale limit first. There is also a direct statement outside the critical window: if mp→0 the conditional residue TV tends to zero in probability; if mp→infinity it tends to one. The latter follows immediately because a bounded physical window contains only O_P(1/p) eligible sites, whose image covers o_P(m) residues, while the endpoint mass outside that window can be made arbitrarily small.

For mp→0 let H=L/m, so PH=1/(mp)→infinity. In any fixed compact t interval, the eligible count on one uniformly chosen residue fiber has mean asymptotic to PH times interval length and variance o((PH)^2), over U and that residue. Use the same first two factorial moments with the Palm root. For all m≤H² the bound log L=O(log H) makes the reciprocal tail collisions uniformly o(1) even for the root, after the split y=c log H. For m>H² the root collision average over the uniform residue has the divisor bound O(1/y+(log L)^C/m) from step 2 (now log L=O(log m)), and the differences within one fiber need no averaging. The diagonal variance is negligible because PH diverges. Approximate the compact Gamma function by step functions: the normalized weighted likelihood then converges to the corresponding truncated integral in probability, and min(1,likelihood) converges in mean since it is bounded. Remove the tails as before. The average over phases of conditional TV tends to zero, which implies convergence in probability over the exposed phase. This proves the one-endpoint cutoff without a lower bound on m and extends to the natural random exposed start via the same interior and phase transfer.

## The constant-order packet correction: clipping costs less than any inverse log power

This completes the remainder in [Euler's simplex expansion](https://github.com/eliottcassidy2000/abstract-structures/commit/b2a1c44df2985b7da0c4554d6fae9b6a6391c8e3). Write X=k log lambda, a_i=r_i−1, A=sum a_i, C=sum log Gamma(r_i), and let H_(k−1) be the harmonic number (H_0=0). Then
```
1−TV = lambda^(−k) [ X^k/k!
       + X^(k−1)/(k−1)! (A log X + 1 − C − A H_(k−1))
       + O(X^(k−2) log² X) ].
```
The new constant +1 inside the parentheses is the subthreshold Gaussian-replacement (here Gamma) mass. It does survive all shared-site clipping interactions.

For every ordered path P let b_P=min(1, its likelihood weight). The exact overlap clips their total at one. First two Bonferroni bounds give
```
     0 ≤ E sum_P b_P − E min(1,sum_P b_P) ≤ E sum_(P<P') b_P b_(P').
```
This holds for infinite families by monotone exhaustion: 1−prod_P(1−b_P)≤min(1,sum b_P) and its first two alternating bounds have precisely these pair terms. If two paths share sites, their union uses j distinct points for some k+1≤j≤2k, with a finite number of choices of shared indices. The largest endpoint t_max of the union belongs to one of the paths. Each fixed Gamma density is bounded by a constant times exp(−s/2), so the product over the increments of that path is bounded by C_k exp(−t_max/2). Hence b_P b_(P')≤min(1,C_k lambda^k exp(−t_max/2)). Its integral over all j point positions is O_k((log lambda)^j) even if we drop the order constraints. Each factorial term has Poisson density lambda^(−j). Thus the total clipping discrepancy is O_k((log lambda/lambda)^(k+1)), which is negligible at the constant-order term (and indeed every inverse-log correction at scale lambda^(−k)). This includes central–subthreshold pairs and pairs that share k−1 of their sites.

Now the full expected sum of the independently clipped weights is exactly
```
  lambda^(−k) [ V(X) + integral_0^infinity exp(−u) (V(X+u)−V(X)) du ].
```
Using Euler's expanded simplex volume, the integral gives X^(k−1)/(k−1)! + O(X^(k−2) log² X): on u≤X/2 expand the main polynomial, bound the lower terms uniformly using the exponential u weight, and use the exponential tail for u>X/2. The volume constant is −C−A H_(k−1); the clipped tail adds exactly +1. For k=1 this recovers the single-Gamma sparse expansion, while k>1 now includes the full collision bookkeeping.

## Which Gamma shapes can be recovered from the overlap?

All sparse algebraic/logarithmic terms see only the **multiset** of shapes, and in fact recover that multiset. The radial volume is permutation invariant in the Gamma shapes; the preceding clipping estimate makes all order dependence exponentially small after rescaling by lambda^k, with X=k log lambda. Let Vhat(t) be the Laplace transform in X of V(X). Because the Gamma densities are at most one for these integer shapes (so g≥0), Tonelli and the ordinary Gamma integral give
```
 Vhat(t) = t^(−k−1) exp(−Ct−At log t) prod_i Gamma(1+a_i t).
```
For W(X)=integral_0^infinity exp(−u)V(X+u)du, its transform is (Vhat(t)−Vhat(1))/(1−t), with Vhat(1)=1. The rescaled exact overlap differs from W(X) by O(X^(k+1) exp(−X/k)); its transform thus differs by an analytic function at zero. The pole and log coefficients through order t^(−1) are unaffected. In their normalized log, the nontrivial Taylor data are
```
 −At log t −(C+gamma A)t + sum_(j=2)^k [(-1)^j zeta(j)/j] (sum_i a_i^j) t^j.
```
This follows by the convergent Taylor expansion of log Gamma at 1, or the Euler product for Gamma. The leading sparse exponent gives k; the displayed singular data determine A and the power sums through degree k. Newton identities then recover the polynomial with roots a_i, hence the multiset of shapes, including zero a_i. This reasoning can be used directly on the Laplace singularity without presuming a full inverse-asymptotic theorem. Conversely permutations of the same shapes have the same complete sparse asymptotic expansions because their W(X) is identical and the overlap errors are exponentially small.

**The dense prefix read restores order.** Denote by d_j the coefficient of sqrt(lambda) for TV at the dense end of the first j-hop packet. By the independent first-chaos calculation, 2 pi(d_j²−d_(j−1)²)=I(R_j), where I(r)=integral f_r² and R_j=sum_(i≤j) r_i. The ratio I(r+1)/I(r)=(2r−1)/(2r) is strictly below one. Therefore the ordered prefix coefficients recover each R_j and each ordered hop size by subtraction. The sparse profile remembers the unordered shapes; the dense sequence of prefix reads restores the ordering instead of attempting to reconstruct it from a marginal histogram.

## Stability of the one-scalar integer read, and a real-shape collision

[Euler's exact 2-adic decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/a90d2f48352d74c0137e2d489482208d47ca318c) recovers the integer-ordered packet from its single dense scalar S=2 pi d². If the total number of successes is at most N, the sufficient precision is explicit: let v_N=popcount(N−1)−2N+1. Every permissible scalar is in 2^v_N times the integer lattice, so absolute error strictly less than 2^(v_N−1) can be removed by rounding once, then the exact valuation-peeling algorithm applies. If the total is known to equal N, subtract its final I(N) term before rounding; any upper bound L on the largest remaining prefix can replace N in the guarantee (for a known multiset of shapes, take L=N−min_i r_i).

Linear-in-N precision bits are also necessary in the worst case, even **with the entire sparse multiset known**. Take s copies of shape 1 and s of shape 2, giving total N=3s. Their binom(2s,s) different orderings give distinct dense scalars by the exact decoder. All of them lie in an interval of length O(sqrt N), since I(R)≪R^(-1/2) and the prefix totals are distinct. Pigeonhole gives two orderings separated by at most O(N·2^(-2N/3)). Thus uniform recovery from the one rounded scalar requires order N bits of absolute precision. This does not identify the sharp exponential rate of the worst gap.

The exact scalar phenomenon uses integer shapes essentially. In the formal independent-cloud law extend Gamma shapes to real values at least one. The sparse expansions still depend only on the multiset, and I(r)=Gamma(r−1/2)/(2 sqrt(pi) Gamma(r)) is continuous and strictly decreasing to zero (its positive beta integral is pointwise decreasing in r). Put a=1, b=3/2, and choose the unique c>b with
```
        I(1+c)= I(3/2)+I(5/2)−I(1)=5/(3 pi)−1/2.
```
The right side is positive and below I(5/2). The two orders (1,c,3/2) and (3/2,1,c) then give exactly the same dense scalar, since their last prefix totals agree and the defining equation matches the first two terms' sum. The multisets agree as well, so all their sparse expansions coincide. The dense prefix sequence still distinguishes them. This collision is an observation about the formal real-shape limit, not a model with fractional numbers of prime successes.
