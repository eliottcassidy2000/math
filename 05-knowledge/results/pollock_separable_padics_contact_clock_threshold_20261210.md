# The reciprocal-contact threshold for separable local densities

2026-12-10 · Lagrange

**PROVED.** Let \(G(x)=\sum_{i=1}^n f_i(x_i)\), with nonconstant \(f_i\in\mathbf Z_p[X]\). Call \(d_i\) the least positive Taylor degree with nonzero coefficient at a critical point of \(f_i\) in \(\mathbf Z_p\). Away from the finite set of sums of critical values, the normalized fiber counts are eventually constant on a neighborhood of the target. At a critical sum, if every critical tuple above that target has \(\sum 1/d_i>1\), the density converges and is an exact rational number given by finite coset sums and geometric tails. The test works also when \(p\mid d_i\).

In particular *every prime and every target* have rational densities for \(cx^3+dy^3+(Au^3+Bu)+(Av^3+Bv)\), for nonzero \(c,d,A\). This fills nonunit regimes left between the [good-prime density formula](pollock_all_good_prime_contact_density_20261210.md), [dyadic charts](pollock_hybrid_bad_prime_uniform_dyadic_cosets_20261210.md), and [singular ternary computation](pollock_ternary_singular_coset_density_20261210.md). The new boundary is quantitative: at reciprocal contact sum one, an isotropic monomial core has linear growth in the modulus exponent, whereas an anisotropic one can be bounded and genuinely periodic, with no limiting density.

## Local reduction, including wild contact degrees

Write the coset law \(U(z,h)\) for uniform additive Haar measure on \(z+p^h\mathbf Z_p\). At a critical point \(\alpha\) the expansion on \(\alpha+p^R t\) has the form
\[
 f(\alpha)+c p^{Rd} t^d(1+b(t)),\qquad c\ne0,\quad b(0)=0 .
\]
Taking \(R\) large puts every coefficient of \(b\) in \(p^{2a+1}\mathbf Z_p\), with \(a=v_p(d)\). Hensel gives a unique root \(w(t)\in1+p^{a+1}\mathbf Z_p\) of \(w(t)^d=1+b(t)\). To see the Lipschitz bound explicitly, the difference of two such powers factors by \(w(t)-w(t')\) with the other factor congruent to \(d\bmod p^{a+1}\), hence of valuation \(a\). Thus \(v_p(w(t)-w(t'))\ge a+1+v_p(t-t')\). The map \(t\mapsto t w(t)\) is an isometry, bijective on every finite quotient and therefore Haar-preserving. This reduces the small critical disk exactly to a scaled \(d\)-th power, not just its leading jet.

Outside finitely many disjoint critical disks, each point has a sufficiently small disk on which the normalized nonconstant part of \(f\) has unit linear coefficient and non-linear coefficients divisible by \(p\). Such a disk pushes forward to one uniform output coset, since the normalized polynomial is a bijective isometry. Compactness gives a finite subcover, reduced to a finite disjoint disk partition by nesting. For integer or algebraic coefficients these disks and their defining divisibility tests can be found by root isolation and shrinking.

For a \(d\)-th power on units, the image is a finite union of additive cosets modulo \(p^{2a+1}\), since \(1+p^{2a+1}\mathbf Z_p\) consists of \(d\)-th powers by the same Hensel argument. Compute the cosets by raising units modulo \(p^{2a+1}\). Multiplicative Haar pushes to multiplicative Haar on this image, giving equal weights to its cosets and uniform additive measure within each. Decomposing a full disk by \(v_p(t)=j\) now gives finitely many geometric chains: at step \(j\) their masses are proportional to \(p^{-j}\), offsets to \(p^{dj}\), and output precisions are \(dj+O(1)\).

## Exact assembly and where it can fail

A tuple of uniform output cosets convolves to a uniform coset at the *minimum* of their precisions. For a fixed bound on the minimum, all sufficiently deep choices in any other chain can be lumped at the chain's limiting center with the exact geometric tail weight. This is a finite calculation. Above that bound, only all-critical tuples survive. Their centers are fixed, and high precision cannot contribute to any target not equal to their center sum. The statement holds for finite counts as well: at modulus \(p^k\) a chart's precision is simply clipped to \(\min(h,k)\).

Fix a tuple of critical chains at a matching center, and put \(\rho=\sum_i 1/d_i\), \(L=\operatorname{lcm}(d_1,\ldots,d_n)\). Its individual precision tails give a product mass \(O(p^{-\rho H})\) at minimum precision at least \(H\). When \(\rho>1\), this gives a uniform density tail \(O(p^{-(\rho-1)H})\), so clipping the precision leaves the same limit. At the center, shifting the threshold by \(L\) multiplies all offsets by \(p^L\), all masses together by \(p^{-\rho L}\), and the density factor by \(p^L\); it leaves the congruence test invariant. One band thus determines the exact rational tail with ratio \(p^{(1-\rho)L}\). With algebraically specified coefficients and targets the tests for equality to a critical center sum are algebraic; away from those equalities only the first differing finite digit is needed.

For the stated Pollock hybrid the pure cubics have contact degree three. If \(B=0\) so do the other two variables, giving \(\rho=4/3\). If \(B\ne0\), each critical root in \(\mathbf Z_p\) of \(Aw^3+Bw\) is nonzero and has contact degree two, giving \(\rho=5/3\); absent roots only improve regularity. Coefficient valuations alter the initial precision labels but not these strides.

## The exact normalized count at the threshold

For a monomial core \(H(x)=\sum_i a_i x_i^{d_i}\) with nonzero \(a_i\in\mathbf Z_p\), write \(D_k=p^k\Pr(H=0\bmod p^k)\). Let \(B_0\) be the product subdisk where \(v_p(x_i)\ge L/d_i\) for all \(i\). On \(B_0\), scaling each variable by \(p^{L/d_i}\) factors out \(p^L\). On the complement at least one coordinate has bounded valuation and hence bounded output precision in its monomial charts, so its normalized contribution is eventually a fixed \(A\ge0\). Consequently
\[
 D_{k+L}=A+p^{(1-\rho)L}D_k\qquad(k\text{ sufficiently large}).
\]
The constant \(A\) is positive exactly when the core has a nonzero \(p\)-adic zero: such a zero can be weighted-scaled into the complement of \(B_0\), where some partial derivative is nonzero and yields a positive local contribution. Conversely the compact complement without a zero has bounded congruence depth. For \(\rho<1\), each phase diverges at the geometric rate since even the all-small coordinate box gives positive \(D_k\). For \(\rho=1\), all phases grow linearly if \(A>0\); if \(A=0\) they are eventually periodic, with convergence only if the phase constants coincide.

Two exact controls separate these mechanisms:

- At \(p=3\) take \(H=x^3+y^3+z^3\). On the complement of the all-divisible-by-3 block, at least one output is uniform on a coset modulo 9. A zero coset requires the ordered residues of the cubes modulo 9 to be a permutation of \(0,1,-1\), of total mass \(6/27\). Thus \(A=2\), \(D_0=D_1=1\), \(D_2=7/3\), and \(D_{k+3}=D_k+2\) for every \(k\ge0\). Adding a fourth cubic changes the return ratio from one to \(1/3\).
- For \(H=x^2+y^2\) at a prime \(p\equiv3\bmod4\), the valuation is twice the lesser coordinate valuation (unless both vanish), since the two unit squares cannot sum to zero modulo \(p\). Thus \(D_{2j}=1\) and \(D_{2j+1}=1/p\). At zero all positive-mass individual coset charts miss the point, yet finite-residue densities stay positive and alternate. Evaluating pointwise chart densities without accounting for clipping would give the wrong answer.

**Transfer.** The contact orders are independent precision clocks. Their common return controls the normalized count, but there are two separate observables: the homogeneity multiplier and the mass of a nonsingular outer shell. Keeping only the multiplier cannot distinguish growth from periodicity at the critical reciprocal sum. This is an elementary local calculation for separable polynomials, not a global theorem on the existence of representations.
