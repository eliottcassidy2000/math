# The same Collatz seed has incompatible real and 2-adic endpoints on an algebraic curve
2026-12-09. **PROVED, conditional only on a trajectory being nonrepeating:** the marked normalized orbit visits every fixed proper real algebraic plane curve only finitely often. This rules out exact confinement to any finite collection of quadratic or cubic arcs, even after a fixed nondegenerate rational chart. It does **not** rule out an unrestricted divergent orbit or prove that a stabilized positive address crosses the coefficient line.

Inheritance: [branchwise Jacobian-one lift](collatz_jacobian_lift_and_normalized_height_20261209.md), [same-seed carry areas and fixed unit contacts](collatz_same_seed_area_unit_contacts_20261209.md), [unimodular landing chart and exact high-bit selector](collatz_unimodular_landing_chart_and_stabilized_height_20261209.md), [the common-address square gluing](collatz_jacobian_glued_square_20261209/README.md), [the winding Jacobian and pulled-back unit metric](winding_jacobian_unit_distance_20261209/README.md), [two-register summable carry](collatz_tensor_endpoint_capacity_and_summable_carry_20261209.md), [Hoffman–Singleton and planar coloring obstruction](eight_case_moore_jacobian_collatz_20261209/README.md), [marked Hadwiger–Nelson cards](hadwiger_nelson_mod19_tournament_20261208.md), and [three flat tilings versus five convex solids](platonic_fermat_berggren_overlap_20261206/README.md). The new ingredient is a global obstruction with separately marked real, dyadic and ternary places, not another local determinant.

## 1. One seed and three marked places

For one fixed positive integer \(n\), put \(x_j=T^j(n)\), \(b_j=x_j\bmod2\), \(o_j=\sum_{i<j}b_i\). In the Jacobian-one lift use
\[
 y_j=\frac{2^j}{3^{o_j}},\qquad H_j=x_jy_j .
\]
No independent residue is selected at another scale. The real affine branch is \((x,y)\mapsto((3^b x+b)/2,(2/3^b)y)\); in the marked \((y,H)\) plane this reads
\[
  (y,H)\mapsto (2y,H)\ (b=0),\qquad
  (y,H)\mapsto(2y/3,H+y/3)\ (b=1).
\]
In either chart \(x=H/y\) is the physical integer.

If the physical trajectory never repeats, \(x_j\to\infty\), and the already proved distinct-column occupancy estimate gives the finite sum \(\sum_j 1/x_j<\infty\). Consequently the exact log carry converges, and
\[
 H_j=n\prod_{\substack{i<j\\ b_i=1}}(1+1/(3x_i))\longrightarrow H_\infty\ge n>0,\qquad
 y_j=H_j/x_j\longrightarrow0
 \quad\text{over }\mathbb R.
\]
Over \(\mathbb Q_2\), \(v_2(y_j)=j\), \(v_2(H_j)=j+v_2(x_j)\ge j\), so the **same points** tend to \((0,0)\). The real limit is instead \((0,H_\infty)\). The ratio at the two places must not be treated as if it converged in the same topology.

There are infinitely many odd steps (a positive integer cannot be halved indefinitely). After the first odd step, all values are units modulo 3. Therefore over \(\mathbb Q_3\), \(v_3(y_j)=v_3(H_j)=-o_j\to-\infty\); the \(y\)-map goes to its polar end. All three regular reads
\[
 (y_j,H_j,1/y_j)\in\mathbb Z[1/6]^3
\]
are \(S\)-integral, for \(S=\{2,3\}\) and the real place. The reciprocal coordinate is essential: its inclusion turns the zero of \(y\) into a missing point of the affine curve.

## 2. Global closure obstruction via Siegel

**Theorem.** If \((x_j)\) is nonrepeating, then for any nonzero \(F\in\mathbb R[Y,H]\) only finitely many \(j\) have \(F(y_j,H_j)=0\). Conversely, if the physical trajectory is eventually periodic, it meets some line \(H=cy\) infinitely often. Thus recurrent exact algebraic confinement in this fixed planar chart is equivalent to eventual physical periodicity.

**Proof.** Suppose a real polynomial of degree \(D\) vanishes on an infinite subsequence. The evaluations of the degree-\(\le D\) monomials at these rational points form rational linear constraints on finitely many coefficients. A nonzero real null vector implies a nonzero rational one: choose a finite rational basis for the row span and solve over \(\mathbb Q\). After factoring the rational polynomial, take an irreducible \(\mathbb Q\)-component with infinitely many points. It is geometrically irreducible: otherwise each rational point belongs also to a distinct conjugate absolute component, and the intersections are finite by Bézout. Remove finitely many singular points and use the smooth projective normalization \(C\). Each retained rational point lifts to a rational point of \(C\).

The function \(Y=y\) on \(C\) is nonconstant: the points have pairwise distinct \(v_2(y_j)=j\). Consider the affine curve with coordinates \(Y,H,Z\) and \(YZ=1\) over the chosen component. On its projective normalization, **every zero and every pole of \(Y\)** is a point at infinity for this affine model. There is at least one pole. If \(Y\) had just one geometric zero \(P\), it would be \(\mathbb Q\)-rational because the zero support is Galois invariant. Take an accumulation point on the compact \(C(\mathbb R)\), and separately one on the compact \(C(\mathbb Q_2)\), along the same infinite subsequence. In both places the function \(Y:C\to\mathbb P^1\) forces that point to be \(P\). In the real topology \(H(P)=H_\infty\) is finite; in the 2-adic topology \(H(P)=0\). Since \(H\) is a rational function over \(\mathbb Q\) and \(P\) is rational, its finite value cannot be different in the two completions. Thus there are at least **two distinct geometric zeros** and hence at least **three missing points** including the pole. By [Siegel's theorem for S-integral points, as stated by Corvaja–Zannier](https://annals.math.princeton.edu/2004/160-2/p09), the affine curve has only finitely many such \(S\)-integral points. This contradicts the infinite subsequence.

If the entire sufficiently late tail were on a single irreducible curve, there would in fact be at least **two** polar ends over \(Y=\infty\). The actual odd steps occur infinitely often, so \(x_j\equiv2\bmod3\) infinitely often; even steps also occur infinitely often, since an all-odd tail would have a positive start congruent to \(-1\bmod 2^k\) for every \(k\). An even step interchanges residues 1 and 2 mod 3, so \(x_j\equiv1\bmod3\) infinitely often. The two 3-adic accumulations above \(Y=\infty\) are distinguished by \(H/Y=x_j\), whose limiting units lie in disjoint residue classes. This enhancement is not needed for Siegel and is not claimed for an arbitrary subsequence.

For the converse, some positive cycle value \(c\) occurs at infinitely many times, giving \(H_j=c y_j\). The conclusion uses the same seed at every time, not orbit segments glued from individually admissible lifts.

## 3. An elementary conic bound, and what cubic adds

There is also a degree-sensitive direct proof at low degree, independent of Siegel. For \(F\in\mathbb Z[Y,H]\) of degree \(d\), let \(F_d\) be its top homogeneous part. Substitute \(H_j=x_j y_j\) in \(F\) and apply the rational root theorem to \(F(t,x_jt)\), after stripping its power of \(t\). Unless \(F_d(1,x_j)=0\), a visit implies
\[
  3^{o_j}\mid F_d(1,x_j),
\]
because \(t=2^j/3^{o_j}\) is in lowest terms. The polynomial \(F_d(1,X)\) is nonzero, so the exceptional zeros account for only finitely many \(x_j\) on a nonrepeating trajectory. Now \(x_j\le K3^{o_j}/2^j\) for a fixed finite \(K\), by the bounded normalized carry. If \(\deg_X F_d(1,X)\le2\), then
\[
 \frac{|F_d(1,x_j)|}{3^{o_j}}
   \ll_F 3^{-o_j}+K^2\,3^{o_j}/4^j
   \le C_F\big(3^{-o_j}+K^2(3/4)^j\big)\longrightarrow0 .
\]
The nonzero divisible value is therefore impossible eventually. In particular every conic, and every cubic with no pure \(H^3\) term, has a direct quantitative exclusion on a simple orbit. If the cubic has a nonzero \(H^3\) term, the same estimate with \(K^3\,3^{2o_j}/8^j\) shows that large visits would have to satisfy \(o_j\ge (\tfrac32\log_3 2)j-O_{F,K}(1)\), about \(0.9464j\), well above the ordinary coefficient line. Siegel handles that residual cubic lane as well as all higher degrees; the elementary inequality alone does not.

## 4. Geometry: what changes from the plane to solid faces

The regular flat tilings \(\{3,6\},\{4,4\},\{6,3\}\) have zero angular defect. The five Platonic surfaces instead close with total defect \(4\pi\); their faces lie on a sphere embedded in three dimensions. Neither classification is a claim about vertex degree two versus degree three. If graph valency is the intended distinction, the diameter-two Moore examples are the pentagon and Petersen; the antipodal dodecahedral quotient is the genuine solid-to-Petersen bridge. The existing repo analyses separate those carriers.

For the planar unit-contact reading, square-lattice directions use \(a^2+b^2\) and triangular directions (including the hexagonal subgraph) use \(a^2+ab+b^2\), in a 60-degree basis. A named unit-distance probe is a conic. After any **fixed** rational chart it is still an algebraic equation, provided its pullback is not identically zero. The theorem excludes infinitely many exact hits to any finite bank of such named contacts, even for a rational chart with a pole along the limit boundary. This adds an arithmetic obstruction beyond the earlier observation that Jacobian one does not preserve a fixed Euclidean metric. Allowing the probe or chart to change independently with the scale escapes the theorem and can hide the fixed input.

Lifting to three coordinates by a rational function of these two does not help with an exact finite collection of marked face boundaries: every nonidentically-zero face equation pulls back to a proper plane algebraic equation. The result leaves room for an independent third state or a genuine inequality budget. It does not conclude which number of colors the plane needs, decide a Jacobian conjecture, or turn the Platonic list into a classification of Collatz branches. The useful solid-side question is still what global constraint could force the same physical orbit onto one of the now-excluded boundary mechanisms, or force a strict budget crossing without exact algebraic containment.
