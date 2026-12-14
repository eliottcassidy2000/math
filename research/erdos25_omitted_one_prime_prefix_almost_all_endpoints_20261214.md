# The optimal omitted-one prefix in a real prime packet

For an integer x, take the packet of **all primes in (x/2,x]** with weights 1/p, and let V(x) be its optimal fractional pair-guard bill on all rows omitting one prime. For almost all integers x→∞, every optimizing prefix keeps
```
k = (1+o(1)) sqrt(2x/log x)
```
primes, and
```
V(x) = x^(−2) [1 + 2 sqrt(2 log x/x) + o(sqrt(log x/x))].
```
Thus only an upper-edge layer of width asymptotic to sqrt(2x log x) is needed, rather than the whole packet. This is a finite certificate price for real prime weights, not the density claim in Erdős #25 and not a pointwise assertion for every x.

## Prime positions at the right scale, unconditionally for almost all x

Use [Zaccagnini's Selberg-integral bound](https://bibliotekanauki.pl/articles/1390756.pdf), theorem in the introduction, with its epsilon parameter set to zero. Write X≤x≤2X, H_X=sqrt(X log X), q_X=(log log X)/log X, and eta_X=sqrt(q_X). Use a grid of O(1/eta_X) integer lengths h from eta_X H_X to 8H_X, spaced by at most eta_X H_X+1. Every nonzero grid length is in the theorem's range. At a fixed length the mean-square bound and Chebyshev show that at most O(X q_X²/eta_X²) endpoints have count error larger than eta_X h/log X. One can take integer endpoints: for integral h the prime count is constant on each half-open unit interval, and variation of the main term there is negligible. The union of exceptional endpoints has size O(X eta_X). On the rest, monotonicity between adjacent grid lengths gives, simultaneously for 0≤h≤7H_X,
```
π(x)−π(x−h) = h/log x + O(eta_X H_X/log X).
```
The interval below the smallest grid length is covered by monotonicity from zero. All constants are absolute. In particular, if p_i is the i-th prime counted downward from x, inversion gives
```
x−p_i = i log x + O(eta_X H_X)
```
through i≤2 sqrt(2x/log x)+O(1). An endpoint convention changes i by at most one, far smaller than the error. These primes are in (x/2,x] for all sufficiently large X. This uses cumulative spacing, not an assumption that each prime gap is near log x.

## First-order matching cost is independent of the partner pattern

Let K=sqrt(2x/log x), delta=sqrt(log x/x), and consider K/2≤k≤2K. Expanding the reciprocal prime weights uniformly for the first k,
```
x w_i = 1 + i delta² + O(eta_X delta + delta²).
```
For any fractional perfect matching on those k vertices, its edge weights sum to k/2 and its weighted sum of (i+j) is exactly Σ_(i≤k)i, because every vertex has incident weight one. The matching choice, including the central triangle on odd prefixes, first enters the quadratic remainder. Therefore the optimal doubled matching price S_k has
```
x² S_k = k + delta² k(k+1) + O(k eta_X delta + k delta²).
```
The [all-weight prefix formula](https://github.com/eliottcassidy2000/math/commit/8dfd5cc501676673ebb738d1adeee9cdf85e8ee6) minimizes V_k=S_k/(k−2). The option of shorter singleton guards does not improve it, since the total reciprocal packet mass is at most one. It follows uniformly on this range that
```
x² V_k = 1 + 2/k + k delta² + O(eta_X delta + delta²).
```
The continuous leading correction is minimized at K, with minimum 2 sqrt(2) delta. At K/2 and 2K it is separated from that value by a positive multiple of delta. [Discrete prefix unimodality](https://github.com/eliottcassidy2000/math/commit/20051a49bbaef589692c3e0a2e1db0e7d956da93) then confines every global minimizer to this test range. Writing k=tK and comparing with the nearest integer to K gives t+1/t−2=O(eta_X+delta), hence t=1+O(sqrt(eta_X)). The displayed price expansion has error O(eta_X delta) inside the brackets. Substituting the cutoff into the prime-position formula gives the width of the retained edge layer.

The shared structure across the symmetric matching and the arithmetic spacing is the *fixed degree-one marginal*, not a coupling of adjacent prime gaps to opposite-rank pairs. [The tourney signed diagonal](https://github.com/eliottcassidy2000/math/commit/49de6d75edd769a1e8568d9c77e70136a3d53fec) was a reminder to identify exactly what an anti-diagonal sum reads. [The archived three-column Cayley boost](https://github.com/eliottcassidy2000/math/commit/466a94ee5695d71cf37037a082cc48d17278997f) illustrates a different normalization whose apparent diagonal order does not give an arithmetic profile. [The aliquot-20 sandwich](https://github.com/eliottcassidy2000/math/commit/bf8fb83406c8fdf6cc687359bf7bb96df20fad1f) supplies a contrasting exact local arithmetic filter; here individual local gaps are deliberately not constrained. The transfer uses actual prime intervals and does not infer a result about arbitrary short intervals or the general union of activated residue rules.
