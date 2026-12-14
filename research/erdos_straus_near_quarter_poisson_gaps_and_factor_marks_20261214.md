# Poisson gaps inside the near-quarter Erdős–Straus window

**Proved for the marked single-antipode rows.** The [short-window sieve](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) locates a row for almost all primes; the [distinct-row Gaussian law](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d) describes the entire window. At much shorter resolution the same rows have a Poisson law, including the size mark of the auxiliary factor. This is neither a gap law for all Erdős–Straus solutions nor a claim of independence for an individual fixed prime.

Let L=log log X, fix 0<epsilon<1 and 0<a<A, and sample p uniformly from primes p≡1 mod 4 in [X,2X]. Use residuals exp(sqrt L)<m≤(log X)^A with m≡3 mod 4. A contact (m,q) is a prime q with exp((log X)^epsilon)<q≤exp(log X/L³), q≡−1 mod m, and q dividing (p+m)/4. Place a point at
```
u = L(log m − aL),       b = log log q / L .
```
On bounded u intervals and b∈(epsilon,1), the counts in finitely many disjoint rectangles converge jointly to independent Poisson variables with means C times their area, where C=(1/4) product_(ell odd prime)(1+1/[ell(ell−1)]). One may also use b=(epsilon,1) as a whole strip, with the original q cutoff understood. Thus the unmarked row locations converge locally to a homogeneous Poisson process of rate C(1−epsilon), and conditionally on the limiting locations the size marks are independent uniform variables on (epsilon,1). In particular the distance in u from a fixed threshold to the next marked row has asymptotically exponential tail exp(−C(1−epsilon)t) at every fixed t≥0. The same statement holds jointly at finitely many distinct interior choices of a, with independent limiting processes.

## The extra input: a thin multiplicative slice

For U→∞ and U≤V≤2U,
```
sum_(U<m≤V, m≡3 mod4) 1/phi(m) = C log(V/U) + O(U^(-1/2)).
```
Indeed write 1/phi(m)=m^(-1) sum_(d|m) mu(d)^2/phi(d). For odd d≤V the remaining index lies in one residue class modulo four. Its harmonic sum on (U/d,V/d] is log(V/U)/4+O(d/U), by integral comparison or partial summation. For d>U the same error is at least a constant and the interval contributes at most a constant since V≤2U. After multiplying by mu(d)^2/[d phi(d)], the summed error is O(U^(-1) sum_(d≤2U)1/phi(d))=O(U^(−3/4)), using phi(d)≫d^(3/4). Extending the main coefficient to infinity costs O(U^(−3/4)), proving the weaker stated bound. For a fixed u interval (alpha,beta], use U=exp(aL+alpha/L), V=exp(aL+beta/L). The main term becomes C(beta−alpha)/L with error o(1/L).

For a fixed b interval (s,t] strictly inside (epsilon,1), Siegel–Walfisz and partial summation give a q-harmonic mass (t−s)L/phi(m), uniformly in the permissible residuals, with total error o(1) as in the baseline sieve. For the whole strip, log log of the upper cutoff equals L−3 log L, which changes the mass by o(1) after multiplication by the thin-slice sum. Therefore the contact expectation tends to C(beta−alpha)(t−s), including the whole-strip version with s=epsilon,t=1.

## Independence and distinct rows

Each q is larger than every m and can hit at most one row. In the independent residue model it emits at most one point, assigned among the disjoint rectangles by its allowed residues. Each category has probability at most (log X)^A/(q−1)=o(1). The product formula for the joint generating function gives independent Poisson limits, since the totals have finite limits and the sum of squared categorical probabilities is bounded by the largest individual probability times their total. Equivalently, all joint factorial moments tend to products of the limiting means.

To transfer the factorial moments, use exactly the [Bombieri–Vinogradov calculation in the global-row proof](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d): fixed total order r uses only moduli 4∏q≤4Z^r=X^o(1), each product occurs in at most r! ordered lists, and each has at most (log X)^(Ar) marked residue choices. This is absorbed by the freely chosen logarithmic saving in Bombieri–Vinogradov, even after normalizing by the number of sampled primes. The same computation works for rectangles at different macroscopic positions because their m sets are disjoint for large X. Joint moment determinacy (Poisson variables have exponential moments) identifies the independent limits. Rectangle convergence and locally bounded first moments give the stated point-process interpretation; the exponential tail also follows directly by taking the zero count on (0,t] in the full strip.

The prior distinct-row bound gives probability o(1) of two eligible q tagging the same m in the whole trimmed window. Thus passing from contacts to distinct marked rows loses no points with probability 1−o(1); one may use the unique witness mark or fix any deterministic tie-break. No packet-collision independence is required. The recent square-weighted and multiple-target sieves certify larger classes of rows, but the proof above does not give their local spacing without controlling their different repeated-contact mechanisms.
