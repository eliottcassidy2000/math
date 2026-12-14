# Binary-sized transitive tournaments with prescribed marked torsion

This compresses the [transitive realization of arbitrary finite abelian gluing torsion](https://github.com/eliottcassidy2000/math/blob/b9d640f5b8882221303e23eff62e3702ec9d8aea/research/transitive_tournament_every_finite_abelian_gluing_torsion_20261214.md), using the [colored cycle gain Smith test](https://github.com/eliottcassidy2000/math/blob/c4d7cca4d3ffa73076e973fc8e34e36fd6e9f555/research/tournament_colored_overlap_cycle_gain_smith_torsion_20261214.md) and the [integral multiset comparison](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md).

Let G=direct_sum Z/n_j with n_j>=2. Then a transitive tournament on at most
\[
1+\sum_j\big(2\lfloor\log_2(n_j+1)\rfloor+2\big)
\]
vertices realizes exactly the square-zero extension with additive torsion G described in the original construction. Its ordinary Hamilton-path count is still 1. Conversely in this shared-pair colored model, a torsion group G in the *linear marked increment module* requires at least \(1+2\log|G|/\log6\) vertices. The logarithmic order is therefore optimal up to constants for this realization problem. The lower bound does not cover torsion that lives only in higher-degree relations of other models.

## Binary construction for one cyclic group

Use a common root r. Every arc s->t of color c compares the two multisets \(\{x_s,u_c\}\) and \(\{x_t,w\}\). Setting a_c=u_c-w and b=x_r-w, the repaired equations are exactly
\[
x_t=x_s+a_c,\qquad (x_s-w)a_c=0.
\]

For a cyclic factor n, put t=floor(log_2(n+1)). Take ordered vertices v_0,...,v_t after r. Color r->v_i by c_i. For every i<t color v_i->v_(i+1) also by c_i. Each pair of equally colored consecutive legs and its rooted shortcut enforce
\[
a_{c_{i+1}}=2a_{c_i}.
\]
On the first two legs this imposes b a=0 and a²=0, with a=a_(c_0): the first leg imposes b a=0, and the next imposes (b+a)a=0. Thus all marks in this block are 2^i a, with v_i offset \(x_{v_i}-w=b+2^i a\).

Write \(n+1=\sum_{\nu=1}^m 2^{i_\nu}\) by binary digits. If it is a power of two, use two copies of its half so that m>=2. Make a **separate** chain from r through fresh vertices s_1,...,s_m, whose successive arcs have colors c_(i_1),...,c_(i_m). Color the shortcut r->s_m by c_0. It is a different arc from every chain leg since m>=2. Its equation gives
\[
x_{s_m}-w=b+(n+1)a=b+a,
\]
so n a=0. The cost is t+1+m<=2t+2 new vertices.

For several factors all blocks have disjoint non-root vertices. Put all of them in a total order extending their chains and orient forward. Give every unused arc its own private color. It eliminates its own mark using the first equation. As in the original construction, the arc between v_(j,0) and v_(ell,0) gives the cross-product a_j a_ell=0: its tail offset is b+a_j and its increment a_ell-a_j, or conversely. All remaining product equations follow: every offset is b plus a multiple of one a_j, and every increment is linear in the a_j. Conversely assigning these offsets and all private marks in the displayed quotient satisfies every arc. This proves the exact ring, not only a surjection:
\[
\mathbf Z[w,b,a_1,\ldots,a_k]/(n_j a_j,\ b a_j,\ a_j a_\ell: 1\le j,\ell\le k).
\]
Every used mark is shared on indicated arcs. No directed cycle or additional Hamilton path is needed.

## A logarithmic lower bound for the linear module

For an arbitrary such coloring on N vertices, eliminate each shared color using one chosen representative arc of that color. Eliminate the common translation by subtracting x_r from all vertex coordinates; w is a separate free coordinate. The remaining linear relations identify the increments of two same-colored arcs, hence have the form
\[
x_t-x_s-x_v+x_u=0
\]
in at most N−1 coordinates. A row has Euclidean norm at most sqrt(6): disjoint endpoints give norm 2, and the largest shared-endpoint case has coefficients (2,-1,-1). Two distinct arcs of a tournament cannot be both orientations of one pair. Dropping the root coordinate can only reduce the norm. If the relations have rank r, the torsion order is the gcd of the nonzero r-by-r minors, and each is at most \(6^{r/2}\) by Hadamard's inequality. Thus |G|<=6^((N−1)/2). In the above square-zero example the prescribed torsion already lies in this linear module, so this lower bound applies.

This is an exact size bound for retaining integral marked defects while the unmarked Hamilton count stays fixed. It neither realizes new unmarked counts for Chan–Pak nor addresses Gilbreath convergence.
