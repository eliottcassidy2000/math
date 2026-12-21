# The growing 3-power wheel is uniform in harmonic jump mass, even with its real-height mark

Kaczynski, 2026-12-21. Extend [Euler's terminal clock](https://github.com/eliottcassidy2000/math/blob/f556d8ab1da7abd035284bc174d6264aca1b60fc/research/euler-collatz-reset-jump-three-power-terminal-clock.md), which correctly notes that the last odd gaps and the real height may be correlated. The trick is **not to discard the gap mark**: the complete time cycle permutes *all* 3-adic unit labels for each individual marked outcome, whatever its real height. This proves joint weighted equidistribution at every power of 3, with a growing-modulus bound.

Use the harmonic jump sums J(M;phi)=sum m(N)/(2N) phi({log_2 N}) over 1<N<=M, with phi Lipschitz on the phase circle as in the [previous wheel note](https://github.com/eliottcassidy2000/math/blob/16456a81eb8f2d5407c7b565d3405902921dc26d/research/collatz-reset-jumps-fixed-wheel-equidistribution-with-mod3-clock.md). Fix q coprime to 6, k>=1, and set P_k=2*3^(k-1). Write J_(r,c) for restriction to N=r mod q and N=c mod 3^k, with c a unit. Then at every fixed q,k,
```
J_(r,c)(M;phi) = J(M;phi)/(q P_k) + C_(r,c)(phi)
 + (1/(8q)) E[f(Y) Psi_(ell(c,A))(floor(log_2 M-log_2 Y)-1)] + o(1).
```
Definitions: Y is the stationary post-odd height, A the stationary terminal mark specified below, f(y)=phi({log_2 y})/y, ell(c,A) in {1,...,P_k} is the unique integer with 2^ell A=c mod 3^k, and
```
Psi_ell(T)=floor((T+P_k-ell)/P_k)-T/P_k.
```
The final term is bounded and P_k-periodic in log_2 M; there is no need to assume its least period equals P_k. The constant has an absolutely convergent transient series. Nonunit c contributes identically zero.

More generally, uniformly for k allowed to grow with M and fixed q,
```
sum_(r mod q, c unit mod 3^k)
 |J_(r,c)(M;phi)-J(M;phi)/(q P_k)| <= C_(q,phi) (k+P_k+1).
```
In particular for 3^k=o(log M), the entire finite residue distribution of normalized harmonic jump mass is asymptotically uniform, jointly with each Lipschitz phase test (for phi=1 this is total variation on residue labels). No statement of total variation on the continuous phase itself is made, since the finite phase measure is atomic.

## 1. The marked stationary clock

Conditional on the t-th raw bit being O, denote by G_i the cumulative distance from t to the i-th preceding odd, with G_0=0. As soon as there are k odd bits available,
```
N_t = 2^t A_t mod 3^k,   A_t=sum_(i=0)^(k-1) 3^i 2^(-G_i) mod 3^k.
```
This follows directly from N being unchanged on even bits and N->3N+2^t on odd bits. The initial numerator's contribution disappears after k odd steps. The terminal mark A_t is always a unit. In the stationary two-sided bit history define A by exactly the same formula, conditional on the current bit being O. The joint distribution (Y,A) records the real height and all the necessary preceding odd times in the *same* history; it need not factor. Since 2 is a generator of (Z/3^k)^*, the function t mod P_k -> 2^t A permutes the units for every fixed A. (Order lifting from 2^2=1+3 gives ord_(3^k)(2)=2*3^(k-1).)

## 2. The common suffix couples both marks

Use the half-time coupling from the previous note: the residue mod q is coupled to uniform after the first half; the artificial real process has an independent stationary start, and the same last half of the bits is used, including the last forced odd. The artificial residue is uniform conditional on the entire stationary real history and suffix, since its affine maps are bijective mod q. If the common suffix contains k odd steps, the actual and artificial terminal A marks coincide, irrespective of their unequal earlier histories. The chance of fewer than k odds there is bounded by a binomial lower tail (and by 1 at short times). For any cutoff B the real-height weighted mismatch of f(Y)1{Y<=B} is exponentially small by stationary interval anti-concentration and fractional-moment contraction, uniformly in B. These comparisons hold in summed absolute value over *all* residue labels, since each outcome contributes to one label only. For example when the two label marks agree, the sum of absolute test differences is just the absolute difference of the height tests; when they disagree it is at most twice the test bound.

It follows, uniformly in B,t,k, that the vector of actual expectations
```
E[f(Y_t)1{Y_t<=B}1{N_t=r mod q,N_t=c mod 3^k}]
```
differs in l^1 from the stationary vector
```
(1/q) E[f(Y)1{Y<=B}1{2^t A=c mod 3^k}]
```
by O_(q,phi)(gamma^t + Pr(Bin(floor((t-1)/2),1/2)<k)). The sum of these errors over t>=1 is O_(q,phi)(k+1): the binomial probabilities sum to at most a constant times the expected waiting time for k successes, which is 2k. This is a bound on the whole residue vector, rather than a separate error for each increasingly numerous residue.

## 3. Count one marked time cycle before averaging the real height

The word expansion at the numerator cutoff gives J_(r,c)=(1/8) times the sum of actual expectations with B=M/2^(t+1). For fixed k, dominated convergence in the preceding coupling shows that replacing these by their stationary counterparts costs an absolutely convergent transient constant plus o(1): explicitly it is 1/8 times the series of differences of those vectors with B=infinity. The unrestricted J similarly equals its stationary sum plus a constant and o(1). For fixed (Y,A) let T=max(0,floor(log_2(M/Y))-1). Exactly T positive times satisfy the threshold. The number among them with 2^t A=c is floor((T+P_k-ell(c,A))/P_k), so the difference from T/P_k is Psi_ell(T). This is the asserted bounded phase response; dropping the max with zero in the formula changes the expectation by O(1/M), since both Psi values are bounded and Y>M/4 in that case. The transient C_(r,c) is the marked constant minus 1/(q P_k) times the unrestricted constant.

For the growing bound no limit exchange is required. The vector coupling costs O(k+1) over all times, the corresponding total unrestricted error O(1); after stationary replacement each marked outcome has P_k possible c labels with count discrepancies bounded by 1. Their total absolute discrepancy is at most P_k, independently of T and A. Include q labels weighted by 1/q, multiply by bounded f, and average. This proves the l^1 bound. Since Cauchy's J(M;1) is Theta(log M), the growing-wheel normalized limit follows.

## Connections

The explicit inverse time mark is a finite cyclic Frobenius comparison in which the missing bit is the old odd-gap record. See [the clock versus cokernel and ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The [Gilbreath conditional seam-bit rule](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) analogously retains only the initial record needed to read a later seam. The [Paley octad matrix gluing](https://github.com/eliottcassidy2000/math/blob/486c38fe38602477ee0ebff309fced5fe2cab211/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md) and the [Pell harmonic menu](https://github.com/eliottcassidy2000/math/blob/9b7bcbfc4b23025386bd0fddb687b4af4da5cda5/research/hardy-erdos367-pell-menu-critical-moment-window.md) distinguish a cycle-averaged readout from the named partner/phase information retained in the bounded correction.

This is an exact arithmetic statement about the reset-jump numerators of the continuous fair-bit comparison; it makes no primality or individual Collatz claim.
