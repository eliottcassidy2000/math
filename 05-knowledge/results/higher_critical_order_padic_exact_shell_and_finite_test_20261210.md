# Higher-order critical charts have an exact finite-field shell test
December 10, 2026. Extend the [Morse depth-two criterion](morse_local_sums_depth_two_and_density_floor_20261210.md) beyond quadratic critical points, when the higher critical order is present in the actual integral germ. This is a calibrated chart theorem, not a claim that a multiple root mod \(p\) automatically lifts to the same order.

Fix \(e\ge2\) with \(p\nmid e\). In slot \(i\), suppose the local chart has
\[
 f_i(c_i+pw_i)=C_i+p^e\alpha_i w_i^e(1+p\,w_i U_i(w_i)),\qquad
 \alpha_i\in\mathbb Z_p^\times
\]
with \(U_i\) restricted integral. Let \(Q(w)=\sum_i\alpha_i w_i^e\), and let \(T\subseteq\mathbb F_p\) be its finite-field image. Then the image of the sum of the charts is exactly \(\sum_i C_i+p^e Q(\mathbb Z_p^h)\), with the following closed rule for \(Q(\mathbb Z_p^h)\):
* If \(\bar Q=0\) has a nonzero solution, the image is exactly the union of full residue cosets with labels in \(T\).
* If \(\bar Q=0\) has only the zero solution, the image is
\[
 \{0\}\ \cup\ \bigcup_{j\ge0}p^{ej}\,\{t\in\mathbb Z_p:t\bmod p\in T\setminus\{0\}\}.
\]
In particular the second case has a persistent valuation clock with period \(e\), not merely a finite congruence issue. Which unit cosets of each shell are present is still a finite-field datum.

## Exact chart reduction and recursive singular slot

The change of variables \(w\mapsto w(1+p w U_i(w))^{1/e}\) is an integral Haar-preserving bijection: Hensel supplies the \(e\)-th root of unity-normalized unit, and the map is the identity plus \(p\) times a 1-Lipschitz integral function. This gives the exact diagonal form. In the residue field every nonzero input vector is regular for \(Q\), since \(p\nmid e\) and all coefficients are units. Thus any value represented by a nonzero vector lifts through its entire output coset. The only possible other input chart is \(p\mathbb Z_p^h\), whose image is \(p^eQ(\mathbb Z_p^h)\) by homogeneity. In the isotropic case this adds no missing residue class. In the anisotropic case every input giving a multiple of \(p\) must lie in that chart, and recursion gives the second formula. The same decomposition gives the density recursion with \(p^{e-h}\) in the singular scaling term, replacing \(p^{2-h}\) in the quadratic result.

## How many same-order slots force a full \(p^e\)-coset?

Let \(g=\gcd(e,p-1)\). Each finite-field one-slot image has size \(1+(p-1)/g\). Cauchy–Davenport therefore gives \(T=\mathbb F_p\) whenever \(h\ge g\), even with different \(\alpha_i\). The zero-target equation over \(\mathbb F_p\) can use degree \(g\) instead of \(e\), because the \(g\)-th and \(e\)-th power images coincide there and are zero only on zero inputs. For \(h>g\), Chevalley–Warning (the number of solutions to one equation of degree less than the variable count is divisible by \(p\)) gives a nonzero zero solution. Thus **\(g+1\)** such slots always fill the entire depth-\(e\) coset of their summed centers. At \(h=g\), just one finite test remains: a nonzero zero solution gives the full coset, otherwise the exact image of its displacement is zero plus all valuation shells with exponents divisible by \(e\). For odd \(e\) and equal coefficients there is already the nonzero zero solution \((1,-1,0,\ldots)\) as soon as two slots are available.

At \(e=2\), the rank-two norm-shell versus full-coset distinction and the rank-three unconditional lift are recovered. At higher order this theorem requires the displayed actual center and calibrated germ. Terms of smaller order that are merely invisible mod \(p\) cannot be dropped: they can unfold the singularity and require their own marked chart.
