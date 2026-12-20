# Sharp error exponent for the cross-power Moore root test

For fixed positive integers \(m,k\), let \(U_n\) be uniform in \(S_n\). [Shannon's retained-return theorem](https://github.com/eliottcassidy2000/math/commit/0f342e29fced4546904b9aede74a3551b0a17081) says the punctured degree-\(m\) Moore bank has final class law \([U_n^m]\), and if \(k\nmid m\) the chance that this return admits a \(k\)-th root tends to zero. In fact there is an explicit positive constant and power:
\[
 \Pr(U_n^m\in (S_n)^k)\sim C_{m,k}n^{\delta-1},\qquad
 \delta=\prod_{p:\,v_p(k)>v_p(m)}\left(1-\frac1{p^{v_p(m)+1}}\right).
\]
If \(k\mid m\) the probability is one. For \(m=1\) this recovers the rate of [Pouyanne's power-image theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v9i1r3). The new product retains the valuation of the generating power, not merely the root test's prime support.

## Safe individual cycles and the remaining packets

For an input cycle length \(L\), write \(g_L=\gcd(m,L)\) and \(\ell=L/g_L\). Its image has \(g_L\) cycles of length \(\ell\). The usual root divisor for that output length is \(d_k(\ell)=\prod_{p\mid\ell}p^{v_p(k)}\). A single input cycle is **safe** if \(d_k(\ell)\mid g_L\). Now \(p\mid\ell\) holds exactly when \(v_p(L)>v_p(m)\), in which case \(v_p(g_L)=v_p(m)\). Thus the safe lengths are precisely those not divisible by any \(b_p=p^{v_p(m)+1}\) for the primes in the displayed product. Their density is \(\delta\) by CRT. Safe cycles add a multiple of the required divisor at their output length, so their inclusion is independent of all packet constraints on the unsafe cycles.

Let \(P_\ell\) be the finite set of unsafe input lengths mapping to \(\ell\). The normalized cycle-index series for the test probability is exactly \(S(z)E(z)\), where
\[
 S(z)=\exp\!\left(\sum_{L\ {\rm safe}}\frac{z^L}{L}\right),\quad
 E(z)=\prod_{\ell\ge1}\ 
 \sum_{\substack{(c_L)_{L\in P_\ell}\ge0\\d_k(\ell)\mid\sum_{L\in P_\ell}g_Lc_L}}
 \ \prod_{L\in P_\ell}\frac{(z^L/L)^{c_L}}{c_L!}.
\]
This uses the uniform-permutation cycle weight \(\prod_L 1/(L^{c_L}c_L!)\). Each unsafe packet has a constant term one and cannot have a selection of exactly one cycle.

## The tail of the unsafe packet bank does not change the exponent

There are at most \(\tau(m)\) candidate lengths per packet, all in \([\ell,m\ell]\). Hence the total mass in its nonconstant part at \(z=1\) is \(O_m(\ell^{-2})\). For every \(0<\alpha<1\) its degree-\(\alpha\) moment is \(O_{m,\alpha}(\ell^{\alpha-2})\): a choice of \(r\ge2\) cycles has size at most \(m\ell r\), and its total weight is bounded by \((\tau(m)/\ell)^r/r!\). Therefore \(E(1)\in[1,\infty)\) and, writing \(e_j=[z^j]E(z)\), \(\sum_j j^\alpha e_j<\infty\). For the latter apply \((x+y)^\alpha\le x^\alpha+y^\alpha\) across packet sizes and sum the single-packet moment, bounded by the convergent product of all the other masses. Nonnegativity justifies the infinite-limit operation.

For a subset \(J\) of mismatch primes, put \(b_J=\prod_{p\in J} b_p\), \(b_\varnothing=1\). Inclusion–exclusion gives the finite product
\[
 S(z)=\prod_J(1-z^{b_J})^{-(-1)^{|J|}/b_J}.
\]
Its singular order at 1 is \(\delta\) and the leading analytic factor there is
\(c_S=\prod_J b_J^{-(-1)^{|J|}/b_J}\).
At another root of unity \(\zeta\) of an order dividing some \(b_J\), let \(I\ne\varnothing\) be the primes dividing that order. Only the subsets \(J\supseteq I\) enter its singular order, and the order is
\[
 \kappa_\zeta=(-1)^{|I|}\delta\,\prod_{p\in I}(b_p-1)^{-1}.
\]
If the sign is negative it is below \(\delta\); if the sign is positive there are at least two different primes, so at least one \(b_p-1>1\). Thus 1 uniquely dominates. Finite-root singularity transfer as in [Pouyanne's periodic-cycle computation](https://pouyanne.perso.math.cnrs.fr/mthroots.pdf#page=7) gives
\([z^n]S(z)\sim c_S n^{\delta-1}/\Gamma(\delta)\).
In particular these nonnegative coefficients are \(O((n+1)^{\delta-1})\). Convolve with \(E\): for \(j\le n/2\) the normalized coefficient is dominated by a constant times \(e_j\), with the correct limit for each fixed \(j\). For \(j>n/2\) the contribution is \(O(n^{-\alpha})=o(n^{\delta-1})\) if \(1-\delta<\alpha<1\), by the proven moment bound. This gives \(C_{m,k}=c_SE(1)/\Gamma(\delta)\).

For a square tested for a fourth root, the sole threshold is four. The false-positive rate has exponent \(-1/4\), with \(E(1)=\prod_{j\ge1}\cosh(1/(4j))\). A sixth power tested for a twelfth root has the same exponent; a fourth power tested for a ninth root has exponent \(-1/3\). These are exact rates for the indicated root tests, not necessarily the optimal likelihood ratio between two nonuniform power distributions.

## Atlas transfers

- [Clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) separates a prime's occurrence from its integral depth. Here the safe length cutoff is \(p^{v_p(m)+1}\), not just \(p\).
- [The guarded Ferrers allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) keeps actual packet boundaries. Input lengths map to a unique output packet, so the unsafe correction genuinely factors.
- [The tilted endpoint convolution](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) motivated proving a moment bound before discarding the late convolution tail. Here the absence of an unsafe singleton makes that tail negligible.

This concerns the finite Moore palette return, not cryptographic schemes or prime adjacency.
