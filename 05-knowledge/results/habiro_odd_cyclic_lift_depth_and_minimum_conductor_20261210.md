# Odd cyclic Habiro repairs: the whole lift depth and its conductor cost

[Gauss's odd cyclic exponent test](https://github.com/eliottcassidy2000/math/commit/b0fcce488b1e471aa5009806925e473cbdcf73ec) reads the obstruction to lifting the full cyclic comparison by one layer. The same arithmetic object has an explicit **all-layer** test, and over \(\mathbf Q\) the conductor cost of each admissible lift is exact.

Let \(p\) be odd and \(\chi:G_K\to\mathbf Z/p^a\) be surjective over a number field. For each finite place \(v\), let \(p^{b_v}\) be the order of the \(p\)-primary group of roots of unity in \(K_v\), and let \(p^{j_v}\) be the order of the image of that torsion group under the local character (via local reciprocity). Then the maximum number of cyclic layers by which \(\chi\) lifts is
\[
                 \boxed{\quad\min_{v:j_v>0}(b_v-j_v)\quad}
\]
with minimum of the empty set equal to infinity. Every finite depth up to that maximum is attained. An infinite maximum here means arbitrarily deep finite lifts; a compatible \(\mathbf Z_p\)-valued lift is not needed for the statement.

Locally, the \(p\)-primary abelian character group has one finite torsion constraint from the \(p\)-power roots of unity, and free \(\mathbf Z_p\)-character directions (including the valuation). On a cyclic group of order \(p^{b_v}\), an element mapping to order \(p^{j_v}>1\) in \(\mathbf Z/p^a\) must map to order \(p^{j_v+h}\) in a lift to \(\mathbf Z/p^{a+h}\). Conversely that is the only obstruction on the torsion factor; free directions always lift. The inequalities are therefore exactly the local lifting conditions.

To see they suffice globally, the extension-class obstruction belongs to \(H^2(K,\mathbf Z/p^h)\). Its localization kernel is dual by [Poitou–Tate](https://www.jmilne.org/math/Books/ADT.pdf) to \(\Sha^1(K,\mu_{p^h})\), which is zero for odd \(p\). An elementary proof of this last fact: if a Kummer polynomial \(X^{p^h}-a_0\) has a root everywhere locally, then every element of the global splitting group fixes some root, by Chebotarev at unramified places. Over \(K(\mu_{p^h})\), a nontrivial element of the translation subgroup would fix no root, so that subgroup is trivial. The remaining splitting group is a subgroup of \((\mathbf Z/p^h)^\times\), hence cyclic for odd \(p\). Its generator fixes a root, which is therefore fixed by the whole group and lies in \(K\). This proves the asserted injectivity and the global formula without a separate embedding theorem.

## Exact conductor cost over the rationals

If \(\chi\) is rational of conductor \(f\), put \(j_\ell=\log_p|\chi(I_\ell)|\). Then the same maximum equals
\[
         \min_{\ell\ne p,\ j_\ell>0}
                 \big(v_p(\ell-1)-j_\ell\big).
\]
When a depth-\(h\) lift exists, its **smallest possible rational conductor** is \(f\) if \(p\nmid f\), and \(p^h f\) if \(p\mid f\). No auxiliary tame prime is necessary. By Kronecker–Weber, choose a lift independently on each primary local factor of the cyclotomic Galois group, taking zero at places that were unramified. A nonzero tame component is always of conductor exponent 1; it lifts at that same prime exactly when its available cyclic order has the required slack. At \(p\) the free \(1+p\mathbf Z_p\) factor has nontrivial character of image order \(p^j\) precisely at conductor exponent \(j+1\); in any lift that order must increase to \(p^{j+h}\). Those lower bounds are therefore attained simultaneously by the stated componentwise construction.

In particular a rational odd-primary comparison is of exponent three exactly when a tame inertia component already spends its entire \(p\)-power budget. A degree-nine character at conductor 19 spends all of it; a degree-three shadow there has exactly one further layer left. The lift-depth invariant is arithmetic and does not construct an absolute shtuka or a mixed-characteristic geometry.
