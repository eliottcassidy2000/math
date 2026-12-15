# Well-separated odd entries on every large prime antidiagonal

**CONDITIONAL.** Suppose the supremum \(\beta\) of the real parts of
the nontrivial zeros of \(L(s,\chi_4)\) is attained. Here \(\chi_4\)
is the nonprincipal character modulo four. The hypothesis holds in
particular under RH for this character. No assumption on zeta zeros is
needed.

Let \(q_0=3,q_1=5,\ldots\) list the odd primes and let
\(g_j=(q_j-q_{j-1})/2\) for \(j\ge1\). Write \(D\) for adjacent absolute
difference. For every fixed positive integer \(m\) there exist
\(\eta_m>0\) and \(n_m\) such that **every** \(n\ge n_m\) has depths
\[
 0=d_0<d_1<\dots<d_m<d_{m+1}=n,\qquad
 d_{i+1}-d_i\ge\eta_m n,\qquad
 (D^{d_i}g)_{n-d_i}\equiv1\pmod2\quad(1\le i\le m).
\]
The two endpoints are spacers with no parity requirement. This excludes
concentration in a bounded number of intervals of sublinear length. In
particular the count after cutting **any** \(o(n)\) depths from each end
tends to infinity. Neither a rate in \(m\) nor a bound for the actual
integer apex follows.

The [power cutoff argument](hardy_gilbreath_polynomial_moving_driver_cutoff_spectral_capacity_20261214.md)
forces one large order unconditionally. The [endpoint counting theorem](gilbreath-rule90-sparse-endpoint-spacing.md)
forces power-many at most endpoints unconditionally. Here we keep every
endpoint at the cost of the stated spectral assumption. A long block of
identical prime residues is unnecessary.

## 1. A scale on which no subinterval repeats rapidly

Let \(p_i=q_{i-1}\), \(c_i=\chi_4(p_i)\), \(S(j)=\sum_{i=1}^j c_i\).
Let \(n\to\infty\) along any subsequence and let \(1\le w_n=o(n)\).
We choose \(X\to\infty\) with
\[
 M=X/\log X,\qquad \sqrt{n w_n}\le M\le n/5,\qquad
 K=X^\beta/\log X.
\]
The key property is that on **no** fixed nonempty open interval
\(J\subset(2,3)\) can the signs at ranks \(i/M\in J\) have period
\(P=o(M)\) along a further subsequence. Here a period requires equality
for all pairs at distance \(P\) in the indicated ranks.

First suppose \(\beta=1/2\). Choose \(X\) so that \(X^{i\gamma}\to1\)
for every ordinate of a nontrivial zero of \(L(s,\chi_4)\).
Indeed the available interval in \(\log X\) has length tending to
infinity. For any finite list of ordinates and any accuracy, times
returning within that accuracy of the identity have bounded gaps.
Cover the closure of the one-parameter subgroup in the finite torus by
finitely many translates of the selected neighborhood, centered at
orbit times \(t_j\). For any time \(t\), some \(t-t_j\) is a return.
Increase the list and precision sufficiently slowly. This requires no
linear independence of ordinates.

By the [prime-rank approximation, §1](gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md),
on compact subintervals of \((2,3)\) we have strong \(L^2\) convergence
\[
 S(\lfloor Mt\rfloor)/K\ \longrightarrow\
 F(t)=-\sqrt{t}-\sum_\rho t^\rho/\rho .
\]
The square term comes from removing prime powers. The uniform local
\(L^2\) tail estimate in that argument allows the finite-frequency phase
limits to be taken first. The zeros in this case all lie on the critical
line by the functional equation. At the returned phases the sum is
particularly useful. By the [primitive character explicit formula, §11.8, first (11.8.3)](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf#page=5),
since \(\chi_4\) is odd and there are no prime powers in \((2,3)\),
\[
 F(t)=C-\sqrt t+\tfrac12\log((t-1)/(t+1)).
\]
The equality holds almost everywhere, which suffices. The smooth
representative has
\(F''(t)=1/(4t^{3/2})-2t/(t^2-1)^2<0\) there.
Thus the chosen profile is nonaffine on **every** subinterval. The
choice of phase avoids inferring this local property from a single
nonzero Fourier coefficient.

Indeed, if the signs had period \(P=o(M)\) on \(J\), pick a small
fixed \(h>0\) and take \(h_n\) a multiple of \(P/M\) tending to \(h\).
On any interior interval with all three arguments inside \(J\),
the second difference of the rescaled sum with step \(h_n\) would be
identically zero. The two blocks each consist of the same number of
complete periods, with the floors shifting by exact integers.
Strong local \(L^2\) convergence and continuity of translation give
the same identity for \(F\), contradicting strict concavity.

Now suppose \(\beta>1/2\) is attained. Any \(X\) in the stated range
works. Here are the details needed to extend the
[local spectral test](gilbreath-rule90-local-spectral-obstruction.md)
from a power-saving period to **every** \(P=o(M)\). Use its selected
zero with \(\Re\rho_0=\beta\). Center the test at
\(X'=p_{\lfloor t_0 M\rfloor}\sim t_0 X\) for fixed \(t_0\in J\), using
a fixed small support radius so all tested primes have ranks in \(MJ\).
The same Mellin calculation gives a lower bound \(\gg X^\beta\)
for the centered prime-power test when the slope is \(o(1)\).
The transform and all its fixed derivative norms are now bounded
independently of \(X\). If \(S(j)\) differs from an affine function
by \(o(K)\) throughout those ranks, the prime contribution is
\(o(K)\,O(\log X)=o(X^\beta)\) by partial summation. The higher powers
cost \(O(X^{1/2}\log^2 X)\). This is impossible.

A period \(P=o(M)\) would give precisely this affine approximation.
By the prime number theorem any one complete period in this range
has prime span \(o(X)\). On that span every partial sum of the
character on primes is \(o(K)\). To check this, first difference the
truncated explicit formula for the weighted prime-power sums at
half-integers, as in the local test. Zeros with real part at most a
fixed \(1/2<\sigma<\min(\beta,4/5)\) cost \(O(X^\sigma\log^2 X)\)
at truncation height comparable to \(X^2\). After division by \(X^\beta\)
the others cost at most a constant times
\[
 \sum_{\Re\rho>\sigma}\min(o(1),1/|\rho|)=o(1),
\]
where the first argument can be the span divided by \(X\), plus \(2/X\).
The zero-density estimate in the local test makes the reciprocals
summable. Remove the higher powers and divide out the logarithm by
partial summation. Centering by the period mean still gives \(o(K)\)
partial sums in a period and hence on every subinterval of the periodic
word. Its mean is \(o(1)\) by the prime number theorem in the two
residue classes over the whole rank interval and \(P=o(M)\).
This completes the proof of the scale property in both cases.

## 2. A finite number of clusters forces a short local period

Let \(x_i=(q_i-1)/2\bmod2\) and let \(y\) be the binary Pascal transform
of \(x_n,\ldots,x_0\). The adjacent XOR rule in the tilted Rule 90
coordinates and Pascal inversion give
\[
 y_k=(D^{k-1}g)_{n-k+1}\bmod2\quad(1\le k\le n),\qquad
 x_{n-u}=\bigoplus_{k\subseteq u}y_k \quad(0\le u\le n),
\]
where inclusion is on binary digits. The first identity uses the half-gap
as the first difference. The inverse follows because each strict interval
in the Boolean lattice has an even number of elements.

Suppose the theorem fails for a fixed \(m\). Along a subsequence the
support of \(y\) is covered by a bounded number of intervals of length
at most \(w_n=o(n)\), with \(w_n\ge1\). Indeed take failing separations
\(1/j\) at increasing \(n\), keep the two end intervals, and greedily
choose a maximal separated family inside. Fewer than \(m\) interior
points suffice, and their neighborhoods cover the rest. Increase
\(w_n\) by two for the depth offset and rounding.

Use the scale from §1. Let \(H\) be the greatest power of two at most
\(M/8\). Among reversed addresses \(u\) whose prime ranks
\(n+1-u\) lie in \((2M,3M)\) choose an entire aligned block
\(aH\le u<(a+1)H\). Such a block fits irrespective of endpoint phase.
Writing \(u=aH+t,\ 0\le t<H\), the
[dyadic projection](../05-knowledge/results/ramanujan_gilbreath_permanent_pascal_weight_from_early_prime_block_20261212.md)
reads
\[
 x_{n-aH-t}=\bigoplus_{j\subseteq t} z_j,\qquad
 z_j=\bigoplus_{h\subseteq a} y_{hH+j}.
\]
The support of \(z\) is contained in the projection of the covering
intervals modulo \(H\). Each projects to at most two intervals of
length \(o(H)\), since \(w_n=o(M)\). Pass to a subsequence on which
their normalized endpoints converge to finitely many points in
\([0,1]\). Choose a fixed \(\lambda>0\) less than 1 and below every
strictly positive limit point.

On the first \(\lambda H\) addresses of this block, only indices
\(j\le t<\lambda H\) can be read. These active \(j\)'s are all \(o(H)\)
uniformly. Thus the inverse sum has a period \(o(H)\), namely the
least power of two strictly above their maximum, or 1 for an empty set.
All submask tests then depend only on the residue of \(t\) modulo
that period. This is the step where the **locations** of the clusters
matter. A bound on the total number of labels in an arbitrary thin
subset would not by itself give the same initial interval.

Since \(H/M>1/16\), upon extracting convergent scaled block endpoints,
the resulting rank interval contains \(MJ\) for a fixed open
\(J\subset(2,3)\) of positive length. Reversal preserves periodicity,
as does changing bits into signs. This contradicts §1. ∎

## Consequence for paths and the missing bound

For fixed \(r,B\), every sufficiently large prime triangle forces more
than \(B\) odd skipped siblings **at depths at least \(\eta n\)** along
every backward path to one of its newest \(r+1\) gaps, for some
\(\eta=\eta(r,B)>0\) under the same hypothesis. Apply the theorem with
\(m=B+r+1\) at endpoint \(n-1-r\). The windows \([d,d+r]\) from
[the path covering proof of (5)](gilbreath-rule90-sparse-endpoint-spacing.md)
are disjoint and stay at depths \(\gg_{r,B}n\). At most \(r\) contain a
right discard. Every other window contains an odd sibling.

This localizes the [fixed-band qualitative result](gilbreath_fixed_terminal_band_all_path_budgets_diverge_20261214.md).
Neither this theorem nor the unconditional density estimate ensures
every suffix can absorb its particular integer driver. For example,
the consecutive-prime windows with equal input bits and apices 0 and 2
in [the borrow calculation, §2](gilbreath_rule90_borrow_and_tournament_edge_register_20261214.md)
show exactly what parity discards. The unattained-supremum case of the
separation theorem also remains open here. In that case the local test
detects a fixed zero strictly to the left of the supremum, and its
power loss cannot be absorbed by a period known only to be sublinear.
