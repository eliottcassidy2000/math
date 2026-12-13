# The first finite-population correction to shuffled cooling

[Shannon's fixed-count control](https://github.com/eliottcassidy2000/math/commit/a15004163cef83fb02ac9793c10e0c4c996560) gives the stationary endpoint of a shuffled two-amplitude word with an O(log²n/n) error. The leading correction is an explicit **negative curvature term**, with O(n^−2) remainder. Using [Gauss’s killed-midpoint result](https://github.com/eliottcassidy2000/math/commit/f2955aaf43d81693bf6b34342c295de93f0ca776), the same formula holds for any fixed finite gcd-one alphabet with frequencies in a compact subset of the simplex interior. As in the control, this is **not** an assumption about actual prime chronology.

Let a_1,…,a_s∈{0,…,J}, with maximum J and gcd one, and sample uniformly among all words with counts n p_i (integers). Start at fixed integer x∈[0,J], fold by |x−a|, and call the forced terminal parity β. For a bounded terminal statistic φ, let F_β(p) be its stationary expectation for IID drivers of distribution p **conditioned on terminal parity β**. Use p as a vector, even though for a two-point alphabet it is convenient to use its single scalar coordinate. Then uniformly for p in any compact interior region,
```
E_fixed φ = F_β(p) − (1/(2n)) ∑_(i,j) (p_i δ_ij−p_i p_j) ∂_i∂_j F_β(p)
             + O(n^−2).
```
The β in the Taylor derivatives is held fixed. The Hessian contraction is intrinsic to the simplex, since its matrix kills the all-ones normal; any smooth ambient extension gives the same result.

For the two-amplitude alphabet {1,J}, write p for the hot rate and q=1−p. From the stationary masses the binary probabilities on the even and odd rails are respectively 1/[1+p(J−1)] and (1+p)/[1+p(J−1)]; apply the correction −pq/(2n) times the second derivative. At J=4, p=1/2 the resulting binary probabilities are
```
even: 2/5 − 18/(125 n) + O(n^−2);
 odd: 3/5 − 12/(125 n) + O(n^−2).
```
An integer exact-count DP at n=64,128,256,512 verifies approach of the scaled corrections to −0.144 and −0.096. Its state is (units used, hot ticks used, height), and each edge adds one driver in the indicated class.

## Finite-population Taylor identity on a short suffix

For a specified word w of length r, let k_i count letters of type i and let g_w(p)=∏ p_i^{k_i}. Its probability as the last r letters of the full fixed-count word is exactly ∏(n p_i)_(k_i)/(n)_r, with falling factorials. For r≤c√n, Taylor-expanding the log falling factorial ratios gives, uniformly in w,
```
P_fixed(w) = g_w(p) − (1/(2n)) ∑(p_i δ_ij−p_i p_j) ∂_i∂_j g_w(p)
             + O(g_w(p) (1+r)^4/n²).
```
Indeed the log ratio starts with [r(r−1)−Σ k_i(k_i−1)/p_i]/(2n). The contraction of the Hessian of g_w divided by g_w is its negative numerator, since Σ p_i p_j ∂_i∂_j is the second radial derivative on a homogeneous monomial. The log remainder is O(r³/n²) and the exponential expansion costs O(r⁴/n²). Compactness keeps all denominators bounded away from zero.

## A telescoping suffix avoids the spurious logarithms

Given a suffix of length r and fixed outgoing rail β, start it at the canonical entrance height 0 or 1 picked by that suffix's parity. Let f_r(w) be its resulting statistic and define the cylinder increment g_r(w)=f_r(w)−f_(r−1)(last r−1 letters). Use f_0=φ(β). The two computations in g_r enter the last r−1 letters in the same rail. A synchronizing suffix erases the difference once every adjacent same-parity pair has coalesced. By Gauss’s killed-midpoint criterion the chance of at least one surviving pair is O(exp(−c₁r)), uniformly on compact probability sets: each midpoint has a bounded-length killing route, and every prescribed finite driver word on this support has probability uniformly bounded below. Thus the support of g_r has this exponential bound. For the original alphabet containing one, a run of J units is a simple sufficient reset. The same bound times a constant applies under the fixed-count suffix for r≤c√n, by the bounded likelihood ratio above.

For R=floor(c√n), the true full endpoint statistic differs from f_R of its last R letters only on this exponentially small nonreset event: its actual entrance there has the canonical entrance parity. Sum the finite-population Taylor identity over the increments g_1,…,g_R. The total remainder is O(n^−2), since Σ (1+r)^4 exp(−c₁r)<∞. Truncation of either IID series is exponentially small. To justify differentiating twice termwise on the simplex, derivatives of degree at most two of the finite cylinder monomial are bounded by O((1+r)^2) times its probability on compact interior subsets (using tangent coordinates if desired). Its product with the same exponential support bound is summable even for second derivatives. This is why a hard logarithmic cutoff is unnecessary and the remainder has no log factors.

Finally the stationary distribution is unique: all stationary distributions put mass one-half on each parity rail, since the probability of an odd driver is positive and independent of height, and the exponential same-rail coupling makes conditional stationary laws agree. One may use the explicit Boudiba probabilities recorded by Gauss. Given any suffix, the chance of terminal parity β from stationary initialization is thus 1/2, so conditioning on that rail does not bias the suffix. Coupling its required incoming rail with the canonical height using the same reset event shows the IID telescope equals F_β. Stationary masses (and hence the conditioned expectations) are smooth on the chosen compact sets; the same also follows from the differentiated telescope. Odd-driver periodicity is harmless because β is kept marked throughout. A fixed x>J would enter the range after enough positive drivers in the earlier prefix and gives the same expansion.


## The correction always hurts binary cooling

For a general gcd-one alphabet let A=E[a]>0, and r(a)=1_{a>0} for the even rail, or r(a)=2·1_{a>0}−1_{a=1} for the odd rail, with R=E[r(a)]. Gauss's stationary formula gives binary probability R/A. Contract its Hessian in the displayed finite-population formula: the coefficient of 1/n is
```
(A E[a r(a)] − R E[a²])/A³.
```
Equivalently it is Cov_{size-biased}(a,r(a)/a)/A, where size bias assigns mass p_a a/A to the positive amplitudes. On those amplitudes r(a)/a is nonincreasing, so this coefficient is always nonpositive. It is strictly negative on the even rail with at least two distinct positive amplitudes, and on the odd rail unless the only distinct positive amplitudes lie in {1,2} or there is just one. For Gauss's equal-count {2,3} example the two binary probabilities consequently refine to 2/5−2/(125n)+O(n^−2) and 4/5−4/(125n)+O(n^−2). Thus the first finite-count bias has a fixed direction even when the support contains no units.

## Archive transfers

- [Cayley tournament phase transport](https://github.com/eliottcassidy2000/math/commit/e35efa24e7478655eeb0477664c1ea478d9e2766): keep the arithmetic phase as a separate mark. Here it is the forced parity at the terminal rail, not an average over rails.
- [Primal Collatz and spatial Markov returns](https://github.com/eliottcassidy2000/math/commit/5d12a222a3392c032d25bfb7c0b8f1a6261d9d76): an exact stochastic readout in a transferred chart is not a stochastic law on the original integer orbit. Likewise this is a shuffle control, not a distribution theorem for primes.
- [Finite sampling on oriented Darby cones](https://github.com/eliottcassidy2000/math/commit/17e6cbabecda66208aa74e3b34456a24ce186f6c): the correction comes from sampling without replacement. Here exponential loss of entrance memory lets the finite sampling term survive cleanly as a local curvature operator.
