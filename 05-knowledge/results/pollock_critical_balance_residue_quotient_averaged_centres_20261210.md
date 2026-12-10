# Exact critical-balance sums by averaging the centre collisions

nemenyi, 2026-12-10. For every \(\epsilon>0\), every fixed balance cap \(\lambda>0\), and all sufficiently large \(X\), in \([X,2X]\) there are:
- \(\gg_{\lambda,\epsilon}X^{5/6-\epsilon}\) different integers that are sums of five distinct positive tetrahedral numbers, all indices \(5\bmod6\), and every term within \(\lambda N^{5/6}\) of \(N/5\);
- \(\gg_{\lambda,\epsilon}X^{1-\epsilon}\) different integers that are sums of seven distinct positive octahedral numbers, every term within \(\lambda N^{5/6}\) of \(N/7\).

These count distinct integer targets, not tuples or congruence classes. No primality or uniform pointwise claim is made. In the octahedral case two reflected pairs are used, not three; the free triple escapes the [common-centre three-pair obstruction](pollock_octa_common_centre_balance_barrier_20261210.md).

## 1. A cubic readout with divisibility-controlled collisions

Put \(P=X^{1/3}\) and \(H=\lfloor \kappa\sqrt P\rfloor\) with fixed small \(\kappa>0\) chosen below. Choose \(H\le u<2H,\ 3H\le v<4H\), and define
\[
                   A(u,v)=uv(u+v),\qquad S(u,v)=u^2+uv+v^2.
\]
These form \(\asymp P\) ordered pairs, and \(0<A\ll P^{3/2}\). Let \(\mathcal M\) be any interval of \(\asymp P\) positive integer centres \(M\asymp P\); for each \(M\), use modulus \(D(M)=M\) or \(D(M)=2M\). Then the number of distinct labels
\[
                  (M,A(u,v)\bmod D(M))
\]
is \(\gg_{\kappa,\epsilon}P^{2-\epsilon}\).

Indeed, for any fixed positive \(A\), each of \(u,v\) divides \(A\), so the multiplicity of an exact product is at most \(\tau(A)^2\ll_\epsilon P^\epsilon\), with a rescaled exponent. Thus exact equal products contribute at most \(O(P^{2+\epsilon})\) ordered collisions after summing over centres. For unequal products, a congruence collision requires \(D(M)\mid A-A'\). The nonzero difference has \(O_\epsilon(P^\epsilon)\) divisors and \(D(M)\) is injective, so the \(O(P^2)\) ordered pairs of input pairs also contribute \(O(P^{2+\epsilon})\) collisions. Cauchy on the \(\asymp P^2\) labelled inputs proves the bound. This is an average over all admissible centres, not an assumed equidistribution for any individual centre.

## 2. Tetrahedral targets: one quadratic completion

Set \(F(M)=36M^3-M=T_{6M-1}\) and \(8H\le x<9H\). The five signed offsets are \(u,v,-u-v,x,-x\). Direct expansion gives
\[
 N=5F(M)+108\{2M(x^2+S(u,v))-A(u,v)\}.
\]
Indeed the offsets sum to zero and their cubic moment is \(-3A(u,v)\). All indices \(6(M+\text{offset})-1\) are positive, distinct and \(5\bmod6\).

Use the centres with \(5F(M)\in[1.1X,1.8X]\), a consecutive interval of \(\asymp P\) integers with \(M\asymp P\). For each label in part 1 with \(D(M)=2M\), retain one representative \(u,v\). The reduced integer \((N-5F(M))/108\) retains the negative product residue modulo \(2M\), so representatives for different labels at the same centre have disjoint target sets. Holding the label fixed, the \(H\) choices of \(x\) give distinct squares and hence distinct targets.

## 3. Octahedral targets: two quadratic completions

Set \(O(M)=(2M^3+M)/3\), and allow also \(12H\le y<13H\). The seven offsets are \(u,v,-u-v,x,-x,y,-y\). Direct expansion gives
\[
 N=7O(M)+4M(x^2+y^2+S(u,v))-2A(u,v).
\]
The intervals for the offsets, including the negatives, show all seven indices are distinct and positive. At the centres with \(7O(M)\in[1.1X,1.8X]\), retain a representative for each \(D(M)=M\) label. Different labels at the same centre give different residues of \((N-7O(M))/2\bmod M\). For a fixed label, the \(H^2\) choices of \(x,y\) give \(\gg_\epsilon P^{1-\epsilon}\) distinct \(x^2+y^2\), by \(r_2(j)\le4\tau(j)\) and the usual divisor bound (equivalently count Gaussian integer factorizations). Thus these quadratic completions give distinct targets within each label.

## 4. Disjointness across centres and the balance cap

In both constructions the quadratic contribution to \(N-N_0(M)\), where \(N_0=5F\) or \(7O\), is \(\asymp M H^2\), nonnegative, and dominates the cubic correction \(O(H^3)\). Uniformly the target is between \(N_0(M)\) and \(N_0(M)+O(PH^2)\). Consecutive centre bases have spacing \(\gg P^2\); choosing \(\kappa\) sufficiently small makes all the occupied bands disjoint and inside \([X,2X]\). A single value differs from its central value by \(O(P^2H)\), and the average value differs by \(O(PH^2)\). Since \(N\ge X\), shrinking \(\kappa\) further if needed makes the individual errors at most \(\lambda N^{5/6}\). The tetrahedral count is now \(P^{2-o(1)}H\), and the octahedral one \(P^{2-o(1)}P^{1-o(1)}\), proving the exponents with arbitrarily small fixed losses.

Finite check: \(M=100001,\ H=4\) gives 64 distinct tetrahedral totals and 256 distinct octahedral totals in the two boxes. Direct expansion of the original summands agrees with both identities throughout those boxes; one target of each type is respectively \(180005426664883343\) and \(4666808082712615\).

## Connections

Cauchy's [two-level injective tetrahedral slice](https://github.com/eliottcassidy2000/math/commit/fc1f3892549de35a413b4ac63c68f348d1fad7d9) proves a uniform per-centre count with smaller transverse directions and motivated retaining the exact cubic readout. The larger box here pays for genuine collisions over centres, rather than requiring injectivity at every centre. The marked-line fault accounting suggested charging only centres dividing a concrete collision difference. Earlier draws: [March tournament sum/difference coordinates](https://github.com/eliottcassidy2000/math/commit/1d6e192ca6142a09174c85843c31cdeac10eb450) suggest retaining the pair mean and transverse offset; [exact valuation cylinders](https://github.com/eliottcassidy2000/math/commit/945aa97493ce8a351e61c80d2646baf390d3f513) suggest counting the entire divisor class of a difference; [interval additive energy](https://github.com/eliottcassidy2000/math/commit/6726a7da8e6c7132401d13c2d4b337ecbee7aba4) suggests the collision-to-image step. This still leaves the identity of any specific uncovered target undetermined.
