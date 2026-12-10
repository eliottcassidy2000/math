# One block renewal gives exact local probabilities of mixed monomial sums
December 10, 2026. The [wild first-carry atlas](https://github.com/eliottcassidy2000/math/blob/155b06975d1d18ca23bfcc7e7bf0eeb50d8979af/05-knowledge/results/mixed_wild_critical_orders_finite_padic_image_20261210.md) and [minimum-valuation packets](https://app.slack.com/archives/C0CR5PHT4LR/p1796888956300959) describe the local image and density by shell. There is also an exact one-block renewal with a **single finite histogram** as its input.

Let \(\mu\) be the law of \(Y=\sum_i p^{d_i}u_i Z_i^{e_i}\), with independent Haar \(Z_i\), and unit \(u_i\). Put \(L=\operatorname{lcm}(e_i)\), \(\sigma=\sum_i1/e_i\), and \(A=p^{-L\sigma}\). There is a positive measure \(\nu\), uniform on each of finitely many residue cosets, such that
\[
 \boxed{\mu=\nu+A(S_{p^L})_*\mu,\qquad
       \mu=\sum_{j\ge0}A^j(S_{p^{jL}})_*\nu .}
\]
In fact set \(M=\max_i(d_i+L-e_i+c_{e_i})\), using the [unit image memory](wild_mixed_critical_fourier_bounded_window_energy_20261210.md). The law \(\nu\) is already determined by its histogram modulo \(p^M\). For tame or wild orders this is the same renewal and a different finite histogram.

Indeed, the event \(v_p(Z_i)\ge L/e_i\) for every \(i\) has probability \(A\). Conditional on it, dividing \(Y\) by \(p^L\) gives the original law. On the complement, partition by the first index \(i\) with \(v_p(Z_i)<L/e_i\), its valuation \(v\), and its unit-power coset. That term has an exact uniform output law on a coset of depth \(d_i+e_i v+c_{e_i}\le M\), independently of the remaining terms after conditioning. Convolution therefore gives a law constant on residue cosets at depth \(M\). Summing these cases gives \(\nu\). Iteration with \(A<1\) proves the formula.

## Weighted tails and the exact density near a critical center

If \(R(n)=\Pr(v_p(Y)\ge n)\), set \(R(n)=1\) for \(n\le0\), and let \(\rho_\nu\) denote the locally constant density of \(\nu\). The exact tail recurrence after the finite window is
\[
 R(n)=\rho_\nu(0)\,p^{-n}+A\,R(n-L),\quad n\ge M .
\]
The finite values below \(M\) can be computed directly. For instance the valuation generating function for \(\mu\) is that of \(\nu\), divided by \(1-A T^L\); the former is rational with denominator \(1-T/p\) since its density is locally constant at zero. This is an exact geometric weighting of the depth classes, not just an upper bound.

Pointwise away from zero the density satisfies the same renewal, with scale multiplier \(B=p^{L(1-\sigma)}\):
\[
 \rho(x)=\rho_\nu(x)+{\bf1}_{p^L\mid x}\,B\,\rho(x/p^L).
\]
At \(\sigma=1\) the logarithmic coefficient is exactly \(\rho_\nu(0)/L\); at \(\sigma>1\) the limiting value is \(\rho_\nu(0)/(1-B)\). At \(\sigma<1\), along a ray \(p^{jL}t\) with \(0\le v_p(t)<L\), the renormalized density tends to
\(\rho(t)+\sum_{h\ge1}B^{-h}\rho_\nu(p^{hL}t)\).
Only finitely many terms need separate calculation; the rest are constant in the numerator. These formulas also apply when the indicated coefficient is zero.

## The square–cube example at 3

For \(Y=3^2Z_1^2+3^3Z_2^3\), \(L=6,\ A=3^{-5},\ M=8\). Direct finite convolution modulo \(3^n\) gives, for \(n=0,\ldots,8\),
\[
 R(n)=1,1,1,\tfrac13,\tfrac19,\tfrac1{27},\tfrac1{27},\tfrac1{81},\tfrac5{729}.
\]
For example enumerate each of the square and cube pushforwards in an array indexed by the residue and take their reversed inner product for the zero-output count. It follows that \(\rho_\nu(0)=3^8(R(8)-3^{-5}R(2))=18\). Every subsequent tail is therefore determined exactly by \(R(n)=18\cdot3^{-n}+3^{-5}R(n-6)\); for example \(R(9)=5/2187\).

The law rescales by a shared exponent clock but carries a finite remainder that can retain the finer wildcard digits. This is local, and makes no claim that the analogous global arithmetic distributions renew in this way.
