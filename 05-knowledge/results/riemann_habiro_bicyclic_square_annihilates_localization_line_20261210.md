# The marked cyclic square annihilates the bicyclic localization line

**PROVED for odd \(p\).** Let \(F\) be a number field and let two **linearly disjoint** cyclic extensions of \(F\) have arbitrary degrees \(p^a,p^b>1\), possibly unequal. For their finite permutation comparisons, the joint exponent is three exactly when some finite place sees the same nontrivial local cyclic field in both factors and that field fails to lift one further cyclic layer; otherwise it is two. This includes \(F\) containing \(\mu_p\), where the coefficient localization kernel can have dimension one. For rational comparisons this gives the same result for the ordinary restricted Habiro algebra. The proof below is about the actual marked square rather than the size of the coefficient kernel.

This settles the linearly disjoint case beyond the two degree-\(p\) axis-reciprocity argument in [the cyclotomic descent note](riemann_odd_habiro_global_cyclotomic_twist_descent_20261210.md). It uses [the explicit bicyclic cocycle](heraclitus_habiro_exact_bicyclic_coefficient_localization_20261210.md) and the [periodic tensor for the marked square](habiro_odd_cyclic_lift_depth_and_minimum_conductor_20261210.md). As in the earlier [quadratic affine-triangle argument](riemann_habiro_all_quadratic_repairs_affine_triangle_20261210.md), passing the true marked class through a smaller readout matters more than describing the full obstruction space. Here one can make the local readouts zero place by place, without a final reciprocity cancellation.

## A primitive which is invisible to the periodic tensor

It suffices to work over \(F(\mu_p)\): its degree is prime to \(p\), preserves the bicyclic quotient and permits restriction–corestriction. Thus write \(k=\mathbb F_p\simeq\mu_p\). Let \(E=\langle g\rangle\times\langle h\rangle\), of respective orders \(m=p^a,n=p^b\). For the sum \(P\) of the two regular permutation orbits write \(C=P/k\) (diagonal unit quotient), \(D=C^*\) (sum-augmentation kernel), and \(M=D\otimes D\). In \(C\) the axis modules \(A=k[x]/x^m\) and \(B=k[y]/y^n\), \(x=g-1,y=h-1\), share their socle \(ks\) where \(s=x^{m-1}=-y^{n-1}\). Set
\[
 a=x^{m-2},\quad b=-y^{n-2},\quad a_1=x^{m-3},\quad
 v=a\otimes s-s\otimes a,\quad
 u=a_1\otimes s-s\otimes a_1,\quad
 w=a\otimes b-b\otimes a .
\]
Here \(m\ge3\) is the precise reason the first-axis predecessor \(a_1\) exists. In \(C\otimes C\) we have \((g-1)u=v,\ (g-1)^2u=0,\ (h-1)u=0\). Also \((h-1)w=v\), and \((g-1)^2,(h-1)^2,(g-1)(h-1)\) all kill \(w\); for example the mixed product is \(s\otimes s-s\otimes s\).

The finite cyclically trivial localization group is one line, represented by \(f(g^ih^j)=jv\) (coefficients reduced modulo \(p\)). If a proper subgroup \(H\le E\) has image on the line \(j=\lambda i\) in \(E/pE\), choose the local primitive \(\lambda u\), so \(d(\lambda u)|_H=f|_H\). If it has image on the vertical line \(i=0\), choose \(w\); the quadratic difference identities give \(d w(g^ih^j)=jv\) whenever \(i\equiv0\bmod p\). Every proper subgroup is covered, because an image spanning \(E/pE\) generates \(E\).

Let \(I_g\) be the augmentation ideal of the first orbit, included in \(D\). The square is the image of a scalar periodicity class under \(k\to M\), \(1\mapsto\tau_g\), where the invariant tensor \(\tau_g\) lies entirely in \(I_g\otimes I_g\). The functional \(s\) evaluates to zero on \(I_g\) (it is a constant function on that orbit), and \(b\) evaluates to zero on \(I_g\) (it is supported on the other orbit). Therefore
\[
        v(\tau_g)=u(\tau_g)=w(\tau_g)=0 .
\]
This is the local primitive computation missing from a localization-kernel dimension argument.

## Arithmetic gluing

Suppose the joint square is everywhere locally zero. For the [finite-module Poitou–Tate pairing](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf#page=63), any class in \(\Sha^1(F,C\otimes C)\) inflates from \(E\): its restriction to the splitting field is a locally trivial homomorphism, hence zero by [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT210.pdf#page=129). Every cyclic subgroup occurs as a decomposition image at an unramified place. Thus the dual class is a scalar multiple of the displayed \(f\), or zero. If any decomposition image is full, it must be zero; otherwise the primitives above work at each place.

When pairing the scalar periodicity cocycle pushed through \(\tau_g\) with \(f\), the global cup cochain is zero since \(v(\tau_g)=0\). In the local-primitive formula each local term is also zero since its primitive evaluates to zero on \(\tau_g\). Therefore the marked square pairs trivially with the entire dual localization group, so it vanishes. The converse is immediate by restriction. The local unequal-field theorem supplies the exact witness criterion; both global orbits are nontrivial \(p\)-power orbits, and odd-primary cohomological dimension bounds the exponent by three.

**Concrete boundary.** Over a field containing \(\mu_p\), this does not prove the same statement for two fields with a nontrivial intersection. Their two orbit actions no longer come from independent cyclic axes, and the displayed dual cocycle calculation does not apply without rebuilding the coefficient module. The fact that the ordinary degree-two coefficient kernel may be genuine but invisible to the marked square is now established in every independent depth, not just when one decomposition group is full.
