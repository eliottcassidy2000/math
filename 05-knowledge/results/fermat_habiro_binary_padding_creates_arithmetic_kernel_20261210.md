# Permutation padding can create arithmetic localization obstructions

This is a finite coefficient theorem in the fully glued binary Habiro repair model. It combines [the unpadded binary exterior test](https://github.com/eliottcassidy2000/math/commit/d606f46ff2afbc8a2d4241d75b16dd4d2d19039e) with [permutation padding](https://github.com/eliottcassidy2000/math/commit/7292b99bf9ed63c6de32c3aa8a55927cc5c29d7d). It does not compute a geometric repaired unit or assert a value for its square.

Let \(k=\mathbf F_2\), \(E=k^r\), and \(C=ks\oplus E^*\), with \(x\in E\) acting on \(\ell\in E^*\) by \(\ell\mapsto\ell+\ell(x)s\) and fixing \(s\). Put \(M=C\otimes C\). Given any finite \(E\)-set \(X\), let \(M_X=M\otimes k[X]\) with the diagonal action. For a family \(\mathcal D\) of subgroups of \(E\) containing all cyclic subgroups, the kernel of degree-one restriction for \(M_X\) is
\[
 \bigoplus_{[x]\in E\backslash X}
 \left(\bigwedge\nolimits^2 H_x\big/
 \sum_{D\in\mathcal D}\bigwedge\nolimits^2(H_x\cap D)\right)^*,
 \qquad H_x=\operatorname{Stab}_E(x).
\]
The identifications use orbit representatives and the exterior-form description. No hypothesis that a stabilizer or a decomposition subgroup is coordinate is required.

## Proof

For one orbit \(E/H\), the coefficient is \(\operatorname{Ind}_H^E(M|_H)\) by the projection formula. Shapiro sends a cocycle to its restriction to \(H\) followed by projection to the coefficient at \(1H\). After restriction to \(D\), the \(D\)-orbits on \(E/H\) each have stabilizer \(D\cap H\). Under their separate Shapiro maps the original restriction is represented by restrictions to \(D\cap H\), up to the action of orbit representatives on the coefficient. For example if \(gH\) represents a \(D\)-orbit and \(h\in D\cap H\), the cocycle identity for \(hg=gh\) shows that projection at \(gH\) of the original cocycle on \(h\) differs from \(g\) times its projection at \(1H\) by \((h-1)\) times a single vector. Consequently all components vanish exactly when the Shapiro class restricts trivially to \(D\cap H\).

Split the surjection \(E^*\to H^*\). Then \(C|_H=C_H\oplus U\), where \(C_H=ks\oplus H^*\) is the fully glued \(H\)-module and \(U\) is trivial. The trivial summand in \(M|_H\) has zero cyclic-local kernel, since a homomorphism vanishing on every line vanishes. The mixed \(C_H\) summands also have zero cyclic-local kernel: a representative on any basis generator of \(H\) must be a scalar multiple of \(s\), and a single linear functional supplies these scalars simultaneously. Since every line in \(H\) occurs as \(D\cap H\), only \(C_H^{\otimes2}\) contributes. Its cyclic-local classes are alternating forms on \(H\). By the unpadded exterior test, restriction to any \(D\cap H\) is zero exactly when the form evaluates to zero on its exterior square. This proves the formula.

If \(\mathcal D\) is instead initially the decomposition images of a Galois extension of number fields with group \(E\), it already contains all cyclic groups by Chebotarev at unramified finite places. The usual global-to-finite reduction is direct here: a continuous cocycle factors through a finite Galois quotient \(\Gamma\) surjecting onto \(E\). Any element in the kernel of this quotient map to \(E\) is conjugate to an unramified Frobenius in \(\Gamma\). Local triviality makes its cocycle value zero, since its action on the coefficient is trivial. Thus the cocycle factors through \(E\), and local inflation from every decomposition image is injective in degree one.

## Exact arithmetic example: zero becomes exponentially many

Take
\[
 K=\mathbf Q\left(\sqrt{17\cdot353},\sqrt{41\cdot1721},\sqrt{409\cdot2593}\right).
\]
In this order the radicals give the three sign coordinates on \(E=k^3\). Each of the six primes is \(1\bmod 8\). The only distinct pairs in the six-prime list with Legendre symbol \(-1\) are \((17,41),(353,409),(1721,2593)\), in either direction. This can be checked by trial division through the square roots for primality and by modular powers to \((q-1)/2\) for the symbols. Thus at the endpoints of each pair the decomposition group is the corresponding coordinate plane \(D_{12},D_{13},D_{23}\), respectively: inertia flips the coordinate containing that prime, and the other coordinate contributed by the negative symbol gives the unramified quadratic direction. At \(2\) and at infinity the images are trivial (positive radicands \(1\bmod 8\)); at every other finite prime the extension is unramified and the image is cyclic.

Without padding the three coordinate planes already span \(\bigwedge^2 E\) via their exterior squares, so the arithmetic localization kernel is zero. Now take \(H=\ker(x_1+x_2+x_3)\) and \(X=E/H\). Each coordinate plane meets \(H\) in a single line, so none supplies any exterior square inside \(H\). The localization kernel has dimension exactly one. For \(d\ge1\), the diagonal \(E\)-set \(X^d\) has \(2^{d-1}\) orbits with stabilizer \(H\). Padding by \(k[X]^{\otimes d}\) therefore gives exact dimension \(2^{d-1}\).

The distinction is that a plane's bivector can lie in the span of detectable bivectors globally even though the plane lies in no single local subgroup. Shapiro intersects each local subgroup with the orbit stabilizer *before* those exterior spans are taken. The two operations do not commute.
