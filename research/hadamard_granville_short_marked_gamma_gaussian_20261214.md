# The short, marked Granville register has a wrapped-Gamma to wrapped-Gaussian transition

This gives a threshold and critical law for the [frozen survivor-index walk used on dense Granville grids](https://github.com/eliottcassidy2000/math/commit/7f4daa59b6c0c827e98af61269a6d11844c2258b). It concerns a jointly marked register retaining the wheel unit, with independent retention, not a new actual-prime result.

Inside a fixed sieve block of physical period Q, follow r further successes from a known survivor. Freeze retention at p and let T denote the number of survivor indices in the joint register: for low odd-residue bits mod 2^k together with the wheel unit, T=phi(Q)2^(k−1). The joint label is a bijection of this cycle. The index jump S is a sum of r independent geometric(p) variables supported on 1,2,... .

* For r->infinity, set A= pT/sqrt(r(1−p)). If A->0, the residue is asymptotically uniform in TV. If A->infinity, its TV from uniform tends to one. If A->L>0 with p<=1/2, the TV limit is the distance from uniform of a standard normal wrapped on a circle of length L. Centering at r/p merely rotates the circle.
* If instead r is fixed, p->0 and pT->L>0, the limiting profile is the Gamma(r,1) law wrapped on a circle of length L, not a Gaussian.

Thus the marked register's limiting cutoff is dictated by its fluctuation scale r^(1/2)/p, and using the full joint register incurs the true cycle length. This is a conditional short-step profile, distinct from the [unmarked total-rank Poisson profile](https://github.com/eliottcassidy2000/math/commit/c4c53d0cb9ac8808e4dd9942c8487cd5ca07d3dd).

## Proof and transfer

For r growing the centered geometric characteristic function at the k-th circle frequency converges to exp(−2pi² k²/L²) for fixed k in the critical regime. This is the centered quadratic expansion: standardized third absolute moments of geometric(p) are bounded uniformly for p<=1/2, and the standardized per-step argument is O(1/sqrt r). For 0<|k|<=T/2 the exact magnitude before centering is [1+2(1−p)(1−cos(2pi k/T))/p²]^(−r/2). When A is bounded it is dominated, for r>=8, by C/(1+k²)^2 using 1−cos>=c k²/T² and the fixed fourth term in the binomial expansion. Therefore Fourier inversion yields uniform convergence of the finite-cycle likelihood to the wrapped normal on the shifted grid. With A->0 individual coefficients tend to zero and the same bound yields TV->0. With A->infinity, Chebyshev puts all but an arbitrarily small mass in an interval of O(sqrt(r(1−p))/p)=o(T) indices, yielding TV->1.

For fixed r use the exact mass P(S=m)=binom(m−1,r−1)p^r(1−p)^(m−r). On compact intervals in pm it is a mesh-p Riemann mass for x^(r−1)exp(−x)/(r−1)!, with negligible tails. Summing by residue fibers and comparing the Riemann histograms proves the wrapped Gamma limit.

To transfer the homogeneous result, use the [short interior freeze bound](https://github.com/eliottcassidy2000/math/commit/7f4daa59b6c0c827e98af61269a6d11844c2258b): at typical starts of rank n, for any subpolynomial r and with a subpolynomial lookahead contained in the block, expose L=ceil(r log² n) survivors. Retention variation gives conditional TV n^(−1+o(1)), and the chance of fewer than r successes is negligible as n grows (also for fixed r). The joint residue is just a read of the endpoint, so projection transfers its limit uniformly in the permitted starts. Crossing a boundary is not covered by freezing.
