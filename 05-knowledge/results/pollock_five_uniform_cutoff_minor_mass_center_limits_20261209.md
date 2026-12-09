# Toward an eventual five-tetrahedral cutoff: two uniformity barriers

Write \(F(u)=(u^3-u)/6\) for the tetrahedral values, positive for \(u\ge2\). The target is **every** sufficiently large integer, not a density-one result. The five-term cutoff is not obtained here. What is obtained is an explicit obstruction to the absolute-value minor-arc route and a quantitative obstruction to freezing the mean of the five indices near the natural greedy center.

The [inherited dyadic five-term theorem](pollock_five_dyadic_power_saving_20261205/README.md) represents all but \(O_\epsilon(X^{5/6+\epsilon})\) integers up to \(X\), even with positive distinct summands in specified compatible congruence rails. Its singular series is bounded below at every target in the given rail. The [finite bridge](pollock_dual_solids_eight_bridge_20261203/README.md) reports a checked five-term initial range through \(61{,}059{,}626{,}188{,}714{,}090\); that is a finite prefix, not an eventual tail. For comparison, taking \(f=F\) in [Brady, Theorem 1](https://arxiv.org/abs/1509.04316#page=1) yields an effectively computable tail for **seven** positive terms: \(F\) is odd, integer-valued, takes 0 and 1 already, and is not \(x^3+6kx\). That is distinct from the explicit octahedral cutoff in the same paper, and does not provide a five-term bound.

## 1. Absolute values on the standard minor arcs are too large even in principle

Use the [straight line from the inherited proof](pollock_middle_axes_20261203/FIVE.md), \(g(x)=F(6x)=36x^3-x\). Take a fixed nonzero smooth weight \(w\ge0\) supported in a compact subinterval of \((0,1)\), and \(S(\alpha)=\sum_{x}w(x/P)e(\alpha g(x))\). The integral \(\int_0^1|S|^2=\sum_x w(x/P)^2\asymp P\) by strict monotonicity. Fix \(\eta>0\) and use exactly the earlier major arcs \(q\le Q=P^{1-\eta},\ |\alpha-a/q|\le Q/(qP^3)\) with reduced \(a/q\).

The inherited complete-sum estimate \(q^{-1}|S(q,a)|\ll_\epsilon q^{-1/2+\epsilon}\), smooth Poisson summation, and nonstationary phase on the support give there
\[
|S(a/q+\beta)|\ll_\epsilon
 Pq^{-1/2+\epsilon}(1+P^3|\beta|)^{-2}+O_A(P^{-A}).
\]
Integrating its square and summing over the reduced numerators bounds the entire major-arc square mass by
\[
\ll_\epsilon P^{-1}\sum_{q\le Q}q^{2\epsilon}+O_A(P^{-A})
=o(P).
\]
So a whole order-\(P\) square mass lies on the minor arcs \(\mathfrak m\). Hölder, with the measure of \(\mathfrak m\) at most 1, now forces
\[
\boxed{\int_{\mathfrak m}|S(\alpha)|^5d\alpha
\ \ge\ \bigl(\int_{\mathfrak m}|S(\alpha)|^2d\alpha\bigr)^{5/2}
\ \gg P^{5/2}.}
\]
The wanted per-target main term is order \(P^2\), not \(P^{5/2}\). Thus estimating a common-weight fifth Fourier coefficient by this absolute integral cannot prove eventual positivity, even with hypothetical perfect pointwise square-root bounds for \(S\). This does not rule out cancellation in the signed integral or a genuinely mixed-support argument; in particular the lower bound is for the repeated common weight, not for a product of five different weights.

One way to state a properly signed target is to define \(M_4(m)=\int_{\mathfrak m} S(\alpha)^4e(-m\alpha)d\alpha\). Then the five-fold minor coefficient is exactly
\[
M_5(N)=\sum_{x}w(x/P)M_4(N-g(x)).
\]
For the band and weights with uniformly positive real density in the inherited proof (or a common weight dominating its five weights), it would suffice to bound this sum **from below** by \(-cP^2/2\) for every large target in the band, where \(cP^2\) is a valid lower bound for the major term. An individual upper bound on each shifted residual is not the same estimate; neither is Bessel's bound allowing infinitely many sparse exceptions. This locates the needed sign on one exact polynomial-shift sum.

## 2. A growing interval with many misses at one fixed center

The [signed phase and sharp spherical bound](pollock_five_slot_mixed_phase_20261208/README.md) give, for \(u_i=C+d_i\ge2,\ \sum_i d_i=0\),
\[
\sum_i F(u_i)-5F(C)=D=CK+J,\quad K=\tfrac12\sum d_i^2,\quad
J=\tfrac16\sum d_i^3,\quad
|J|\le K^{3/2}/\sqrt{10}.
\]
The earlier note gives the first nonzero fixed-center gap \(C\). A quantitative extension holds on a much longer interval: for \(Y\ge C\), the number of distinct positive repairs \(D\le Y\) at this center is \(O((Y/C)^{5/2})\), with an absolute constant. Indeed \(d_i\ge2-C\) gives \(J\ge-(C-2)K/3\), hence \(K\le 3Y/(2C+2)\). For fixed integral \(K\), the admissible heights lie in an interval centered at \(CK\) of width at most \(2K^{3/2}/\sqrt{10}\). Count its integer slots and sum these bounds. In particular for \(Y=C^{5/3-\epsilon}\), \(0<\epsilon<2/3\), the represented fraction at this center is \(O(C^{-3\epsilon/2})\). This holds even though that center passes the modular residue tests.

There is a precise interpretation at actual large targets. For \(N=5F(C)+D\) with \(0<D\le C^{5/3-\epsilon}\) and \(C\) large, the largest total of the five positive indices not ruled out by convexity is \(5C\): the minimum with total \(5C+1\) is \(4F(C)+F(C+1)=5F(C)+C(C+1)/2\), by discrete convex balancing. Thus for almost every height in these windows, **any** five-term representation must use an index total below the largest feasible one. The method cannot freeze the Ferrers row sum at the maximal value and hope that local solvability fills the remaining arithmetic. This is not a nonrepresentation theorem for unrestricted five terms; it identifies which global mark must move.

One can turn this into a constraint on **all other centers** at these targets. When a representation has total \(S\le5C-1\), let \(\mu=S/5\), \(R=\max_i u_i-\min_i u_i\), and \(d_i=u_i-\mu\). The exact Taylor expansion gives
\[
N-5F(\mu)\le(\mu/2+R/6)\sum_i d_i^2\le (3C+R)R^2/5 .
\]
For the last inequality the variance of five numbers in an interval of length \(R\) is maximized at its endpoints: round coordinates successively to an endpoint using convexity of the variance. The maximizing endpoint multiplicities are 2 and 3, giving \(\sum d_i^2\le6R^2/5\). On the other hand
\[
N-5F(\mu)\ge5(F(C)-F(C-1/5))=(1/2+o(1))C^2 .
\]
If \(R/\sqrt C\) is bounded, comparison forces \(R\ge(\sqrt{5/6}-o(1))\sqrt C\); unbounded span already satisfies the lower scale bound. Thus for the density-one subset of these short windows excluded at total \(5C\), **every** five-term witness has index spread of order at least \(N^{1/6}\). Any eventual-coverage construction that keeps all indices within \(o(N^{1/6})\) of each other misses arbitrarily large targets, even if it can vary the mean. This is a constraint on putative representations, not a disproof of Pollock.

## 3. Where to push for the requested cutoff

The forward goal remains a signed saving on the shifted four-term errors, or a construction that uses changing index totals to rescue every exceptional height. The [existing five-slot affine obstruction](petersen_pollock_cancellation_and_fermat_tape_20261208.md#1-exact-dimension-theorem-for-affine-cubic-cancellation) already excludes obtaining Brady's ternary quadratic repair by simply flattening five affine slots; the new estimate excludes a different route, namely relying on unsigned minor mass. Neither removes the need to handle arbitrary absolute targets.

The two useful outputs of this pass are therefore a pointwise target of the right scale (\(P^2\), with sign) and a growing family of explicit windows on which a maximally balanced fixed-total search misses almost everything even before the large-sieve issues. They narrow the next proof attempt; they do not turn the effective seven-term theorem or the finite five-term prefix into the requested cutoff.
