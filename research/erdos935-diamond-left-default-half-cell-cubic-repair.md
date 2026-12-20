# One half cell belongs to the left default at cubic order

[Shannon’s local repair](https://github.com/eliottcassidy2000/abstract-structures/blob/0bf2b4d4bb8f8e77a111a255b09eb68b8eba9ee8/abstract-concepts/erdos935-diamond-two-default-tails-one-third-repair.md) sends the first third of one cell to the shared default. Combining the [two-default structure](https://github.com/eliottcassidy2000/math/commit/501195a242f4f7a2ea74f996a8c05866fbb53ba4) with the [right-tail cubic series](https://github.com/eliottcassidy2000/math/commit/840093b6d14c828d38da59aa68e1e205f7b8e078) gives the full left-end repair ladder. When all interval widths may be rebalanced, the left default should consume **one half of a metric cell**, not one third. Its cubic improvement is \(S^3/12\), which is \(9/5\) of the one-cell repair.

Let \(y=\Phi(v)=S^{-1}\int_0^v A^{1/3}\), \(L_0=S^3/12\), and use \(M\) labels including one default. Send \(y\in[0,\sigma/M]\) and \(y\in[1-\tau/M,1]\) to the same default, with \(\sigma\ge0,\tau>0\) fixed, and split the middle into \(M-1\) equal metric intervals. The missed edge coefficient is
\[
 D_{M;\sigma,\tau}=\frac{L_0}{M^2}
 +\frac{\Lambda(\tau)+(4\sigma^3-3\sigma)L_0}{M^3}+o(M^{-3}),
\]
where \(\Lambda(\tau)\) is the preceding right-tail series. For each prescribed \(\tau\), the unique optimal \(\sigma\) at this order is \(1/2\), giving cubic coefficient \(\Lambda(\tau)-L_0\). No optimality over arbitrary finite-label shapes is claimed.

## Exact additive effect of the left cutoff

Let \(R_v(t)=R(vt)\). At \(v=0\) the profile is constant, so \(J(R_0)=0\) and its linear derivative vanishes. The Hessian metric gives \(J(R_v)=\tfrac12 A(0)v^2+O(v^3)\). Therefore the missed coefficient of the left default is
\[
 2\int_0^{\Phi^{-1}(\sigma/M)}J(R_v)\,dv
    =\frac{S^3\sigma^3}{3M^3}+o(M^{-3})
    =\frac{4L_0\sigma^3}{M^3}+o(M^{-3}).
\]
The default bucket is already uninformative in the edge limit, so assigning the left slice to the same bucket does not add a cross term to this coefficient.

The common finite-cell metric width becomes \(d=(1-(\sigma+\tau)/M)/(M-1)\). Its baseline contribution \((M-1)L_0d^3\) gains \(-3\sigma L_0/M^3\) relative to the case \(\sigma=0\). The physical-scale endpoint limits of every fixed index from the right remain unchanged: \(Md\to1\) and the right cutoff remains \(\tau/M\). The absolute summability of the midpoint errors from the right-tail proof still holds, so the right series is unchanged. This proves the additive formula. Differentiating \(4\sigma^3-3\sigma\) gives the half-cell rule.

## If only the first n names can move

Fix \(n\ge1\) and leave every boundary after the first \(n\) original active cells unchanged. Modify only their initial segment by sending a slice of length \(\sigma/M\) to the left default and retaining \(n\) consecutive named cells. At cubic order their best lengths are equal by convexity of the cubic local cost. The relative correction in units of \(L_0/M^3\) is exactly
\[
 4\sigma^3+n(1-\sigma/n)^3-n,\quad 0\le\sigma\le n.
\]
Its minimizer is \(\sigma=n/(2n+1)\), and its improvement is
\[
 n-\frac{4n^3}{(2n+1)^2}=\frac{n(4n+1)}{(2n+1)^2}.
\]
Thus the single-cell one-third rule gives \(5/9\) of the globally rebalanced improvement; two cells give \(18/25\); the finite ladder increases to one. All these statements hold with the original asymptotic cell width \(1/M+O(M^{-2})\), so they also apply locally to the prescribed right-tail family.

This distinguishes the first physical piece from its label, as in the [rooted tournament fiber census](https://github.com/eliottcassidy2000/math/commit/d10cf4dd6a0311427b4c003cb04651655e4ebc95). The [tree default comparison](https://github.com/eliottcassidy2000/math/commit/6a03332b888f2f715b7eeb404d0128e29281022e) suggests allowing the same default at both ends; the [compact entropy midpoint law](https://github.com/eliottcassidy2000/math/commit/3c62c45262a76fa26679ff406aa759fbca47e408) separates the interval retuning cost from the two boundary contributions. These are iterated edge-coefficient asymptotics in the pulse model.
