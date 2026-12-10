# Finite-rank tomography for near-logarithmic Smith runs

A [two-rank seminar example](https://app.slack.com/archives/C0CR5PHT4LR) showed different normalized repair profiles can favor different marked runs. The profiles do more than separate that example: a fixed number of arbitrary distinct rank offsets decodes the inventory of run lengths exactly in the limiting mean measures. The proof relates the marked Smith exposure chart to the repo's use of sparse probes and successive carry windows: the correct object to keep is the rank profile, not a single aggregate or an unscaled Poisson count.

## Limiting marked profile

Fix integer base \(p\ge2\), let \(m\to\infty\), and take dimensions \(d=d_m\) with \(d/p^m\to\alpha\in(0,\infty)\). Use a cyclic word of length \(t=t_m\), with \(\log d=o(t)\), \(t\le d^C\) for some fixed \(C\), otherwise all zero except for a fixed finite number of isolated maximal-digit runs of lengths \(m+n\), where \(n\) is a fixed integer for each run. Assume the zero gap following each run tends to infinity. The starting positions divided by \(t\) converge, allowing coincident limits. Let \(\nu_n\) be the atomic counting measure of limiting run locations of type \(n\).

At offset \(k\ge1\) fixed, normalize the exact conditional mean measure for repair sites by \(w_{d,k}=k^{d-1}/(d-1)!\), not by the total observed count. Then the limit is
\[
 \mu_k=\sum_n F_p(\alpha p^{-n}/k)\nu_n,\qquad
 F_p(y)=\sum_{j\ge0}e^{-p^j y}.
\]
Indeed the [exact deletion formula](affine_smith_full_residue_inhomogeneous_poisson_20261210.md) expresses a site's probability as the chance that the sum of \(D=d-1\) independent uniforms on \(\{0,\ldots,M-1\}\), \(M=p^t-1\), is at most \(M(k-1+\zeta)\), with \(\zeta\) its numerical rotation. Stars and bars minus the upper-face counts gives the ratio \(w_{d,k}^{-1}P=(u/k)^D(1+o(1))\) uniformly when \(u=k-1+\zeta\) stays close to \(k\): the error from binomial to power is \(O_k(D^2/M)\), and the union bound for a coordinate exceeding its limit has relative size \(O_k(D(1-c_k)^D)\) for some \(c_k>0\) (zero if \(u<1\)). At any \(u\ge0\) the upper bound is \(((u+D/M)/k)^D\), directly from the unconstrained count. Cold sites have \(\zeta\le1/p\), so their total normalized mean vanishes even after summing over \(t\).

At the site \(j\) steps into a run of type \(n\), the remaining maximal prefix has length \(\ell=m+n-j\). Its deficiency complement has \(1-\zeta=p^{-\ell}(1-\eta)\), where the next zero gap gives \(\eta\to0\) uniformly over the run. For fixed \(j\), \((u/k)^D\to e^{-\alpha p^{j-n}/k}\). The same stars-and-bars upper bound is \(O_k(e^{-c p^j})\) with \(c>0\) uniform within each fixed type, since \(D p^{-\ell}\) is comparable to \(p^j\) and \(D^2/M=o(1)\). This is summable and all these sites converge to the run location, since \(m=o(t)\). This proves the formula against continuous test functions.

## Arbitrary ranks recover arbitrary sparse offsets

Let \(n_1<\cdots<n_s\) be any distinct integers, not necessarily consecutive. For any \(s\) distinct positive rank offsets the matrix \(F_p(\alpha p^{-n_j}/k_i)\) is nonsingular. Moreover its minors of a fixed size have the same strict sign when rows and columns are ordered consistently.

To prove it, write \(y_i=\alpha/k_i\). Keep column \(1\) and replace each later column by its difference with the previous original column, using
\[
 F_p(p^{-n_j} y)-F_p(p^{-n_{j-1}}y)
     =\sum_{h=n_{j-1}+1}^{n_j}e^{-p^{-h}y}.
\]
The kept column is a sum over the preceding infinite frequency band, and the new columns are sums over pairwise disjoint successive bands. Multilinearity expands the determinant into exponential determinants with separately ordered rates and arguments. These determinants never vanish, and have the same sign: a nontrivial linear combination of \(s\) real exponentials with distinct exponents has at most \(s-1\) distinct zeros, by dividing out one exponential and inducting with Rolle's theorem; orientation is constant on the connected domain of ordered rates and arguments. The sum is absolutely convergent at positive arguments. This is the [strict exponential-kernel positivity mechanism](https://math.iisc.ac.in/~khare/teaching/Math341-notes.pdf#page=38), preserved by the disjoint first-difference bands.

Consequences:

* If the allowed type set has cardinality \(s\), any \(s\) distinct fixed ranks linearly recover every measure \(\nu_n\), location by location even when types share locations.
* If only a bound of \(J\) live types is given, any \(2J\) distinct fixed ranks uniquely recover the entire profile among inventories with at most \(J\) types, even with no prescribed offset range. A difference of two such inventories has at most \(2J\) columns. For a finite calibrated offset range one may enumerate candidate supports and solve any corresponding square submatrix, testing unused rows.
* For arbitrary nonnegative real weights, \(2J-1\) ranks are insufficient: take \(2J\) ordered types and the signed vector of maximal cofactors. It spans the kernel and alternates strict signs by the minor theorem, giving equal readings for two distinct positive \(J\)-type inventories concentrated at the same point. This sharpness is for weighted mixtures, not a claim about integer run multiplicities.

The readout is a statement about exact normalized expectations. Polynomial exposure is not enough to get those expectations reliably from one realized draw: unnormalized probabilities still vanish on the factorial scale.
