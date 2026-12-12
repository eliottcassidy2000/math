# Sharp exterior-trace budgets at one power, in every rank

Generalizes [the rank-four two-budget transition](https://github.com/eliottcassidy2000/each-problem/commit/539aa755bf97844548747316224ca1730cccc79a). This is a local extremum, not a global Ramanujan estimate or a bound for an entire time window.

Let β be a reciprocal-conjugate multiset of n nonzero complex numbers. Put m=floor(n/2), s=n/2 and require |e_j(β)|≤C_j for 1≤j≤m, with prescribed C_j≥0. Thus if β consists of the Kth powers of normalized Satake nodes, the bounds are on the traces of the first m exterior powers at that **one** K. Define

    F(u) = [Σ_(1≤j≤m, j<s) C_j cosh((s−j)u)
                         + 1_(n even) C_m/2] / cosh(su).

If F(0)≤1, every admissible multiset lies on the unit circle. Otherwise the **sharp** bound for max |β_i| is exp(u_*), where u_*>0 is the unique solution F(u_*)=1. Equality in the escaping case, up to common rotation, is realized by exactly the polynomial

    P_*(z) = z^n + 1 − Σ_(1≤j≤m, j<s) C_j (z^(n−j)+z^j)
                         − 1_(n even) C_m z^m.

For actual normalized Satake packets at a fixed residue size, the same extremum at the level of formal parameters is achievable by spherical unitary representations for all sufficiently large powers K. One first takes reciprocal-conjugate Kth-root lifts of the displayed roots; their largest modulus tends to one as K rises. This makes no assertion that they appear in any global cuspidal representation.

## Ellipse proof

Rotate a largest root to R=e^u>1; this only rotates elementary coefficients by phases. Write P(z)=Σ_(j=0)^n p_j z^(n−j), with p_0=1 and p_n=e^(2iθ). Conjugate reciprocity gives p_(n−j)=p_n conj(p_j). After division by R^s e^(iθ), the endpoints of P(R) form the complex vector

    2 cos θ cosh(su) − 2i sin θ sinh(su).

For each pair of indices j,n−j put c_j=p_j e^(−iθ). Its contribution is

    2 Re(c_j) cosh((s−j)u) + 2i Im(c_j) sinh((s−j)u).

The coefficient in the middle, if present, is real after this normalization and has magnitude at most C_m. Divide the real and imaginary axes by 2 cosh(su) and 2 sinh(su), respectively. The endpoint vector now has Euclidean norm one. Each paired contribution lies in an ellipse whose largest semiaxis is horizontal, since for 0≤k<s and u>0,

    sinh(ku)/sinh(su) ≤ cosh(ku)/cosh(su),

as follows by comparing tanh. Therefore the norm of the sum of all the contributions is ≤F(u). Since P(R)=0, any escaping root has F(u)≥1. The ratios cosh(ku)/cosh(su) strictly decrease for k<s, because k tanh(ku)<s tanh(su); they tend to zero. This proves the upper bound.

The displayed polynomial has all the required coefficient bounds with equality, is real and reciprocal, and has exp(u_*) as a positive root by construction. It attains the upper bound, including all multiplicities. For equality in the triangle inequality each nonzero ellipse contribution must lie on its horizontal major axis: the vertical semiaxis is strictly shorter, including the middle term of zero vertical width. The endpoint is consequently horizontal as well, p_n=1, and all the normalized coefficients have negative real phase. This gives the equality classification. An arbitrary prescribed unit determinant is obtained by rotating the whole packet; magnitudes are invariant under this operation.

For the local unitarity upgrade, at a place of residue size q pick K with exp(u_*/K)<sqrt(q). Lift each on-circle root by a unit-modulus Kth root, and lift each off-circle pair by a paired choice with equal phase and reciprocal radii. Every such pair is a rank-two complementary series in its open unitary range, and unit roots are characters. Normalized parabolic induction gives the spherical unitary principal series; the ratio of any two inducing characters has magnitude strictly between q^(-1) and q, so the usual rank-one reducibility criterion is avoided. See [Tadić](https://numdam.org/articles/10.5802/aif.1046/) and [Zelevinsky](https://www.numdam.org/item/10.24033/asens.1379/), as in [the blind-window unitary construction](https://github.com/eliottcassidy2000/abstract-structures/commit/f61960cbbc0736835fdb1539ce7b520a08d1627a).

## Checks and use

- At n=4 put C_1=2a and C_2=2b, and X=cosh(u_*). Then cosh(2u_*)=2a cosh(u_*)+b. Hence X=(a+sqrt(a²+2b+2))/2, exactly the two-budget extremizer. The second hyperbolic/Chebyshev coordinate is a−X, which crosses −1 at b=2a+1.
- In even rank 2m the substitution t=(z+z^(-1))/2 makes the extremizing polynomial z^m times the ordinary degree-m Chebyshev polynomial 2T_m(t)−2Σ_(j<m)C_j T_(m−j)(t)−C_m. The number of escaping reciprocal pairs equals the number of roots of that polynomial outside the real interval [−1,1], with multiplicity. This gives a finite exact procedure for finding higher-rank budget regime boundaries, rather than assuming the rank-four split persists unchanged.
- With only the ordinary trace known, the missing exterior bounds are not zero; they are absent. The theorem cannot be used by setting them to zero without a separate proof. With full-time windows, the same packet must realize every time, so independently maximizing each anchor is likewise invalid.

The archive cues are [the Pythagorean spectral midpoint filter](https://github.com/eliottcassidy2000/math/commit/353fae5cad9e12b77945b202f7248d8c2212f3c2), where the right scaling distinguishes circle and hyperboloid; [joint Kummer Newton gluing](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), where the same marked frame precedes the norm comparison; and [the spectator-switch dice isolator](https://github.com/eliottcassidy2000/math/commit/ef34f7bfab1087691fc59ab83a1e5de45ff0a7cd), where aligning the active phase is a constructive extremal step, not a consequence of the separate magnitude budgets.
