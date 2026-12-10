# The population clock is governed by lattice indices, not individual denominator choices

December 10, 2026. The [general integer clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796883370383209), [Pfaffian lift](tournament_antipodal_ray_capacity_lift_pfaffian_kernel_20261210.md) and [clean antipodal cloning](https://app.slack.com/archives/C0CR5PHT4LR/p1796883502260789) give a more intrinsic arithmetic invariant. It classifies **all sufficiently large odd orders with zero loss**, and supplies a common period for the actual regular-tournament deficit that can be smaller than the lcm of any conveniently chosen population denominators.

Fix a signed objective. Normalize its rational ray kernel \(W\) so that the ceiling for an integer population \(x\) is \(x^{\mathsf T}Wx\), and let \(\lambda=\max_{p\ge0,\ \mathbf1^{\mathsf T}p=1}p^{\mathsf T}Wp\). For a continuous maximizer \(p\), write \(I=\operatorname{supp}(p)\) and \(J=\{j:(Wp)_j=\lambda\}\), its tight set. Define
\[
 d_{I,J}=\gcd\left\{\mathbf1^{\mathsf T}z:
 z\in\mathbb Z^I,\quad W_{J,I}z=\lambda\,(\mathbf1^{\mathsf T}z)\mathbf1_J\right\}.
\]
Only types \((I,J)\) actually realized by maximizers are used. For a maximizing support \(I\), also let \(d_I=d_{I,I}\). The gcd is taken positive. These numbers are obtained from the integer kernel of a rational matrix, for example by clearing denominators and taking a lattice basis by Smith normal form.

The two conclusions are:

1. **Zero-loss spectrum.** At all sufficiently large odd \(n\), the actual regular-tournament optimum equals \(\lambda n^2\) exactly when \(d_I\mid n\) for at least one maximizing support \(I\).
2. **Period bound.** Index the deficit by odd order \(n=2k+1\). It has an eventual period dividing \(\operatorname{lcm}_{(I,J)}d_{I,J}\). Its zero indicator has least eventual period \(\operatorname{lcm}\mathcal D\), where \(\mathcal D\) is the set of odd values \(d_I\) after removing duplicates and discarding every value divisible by another retained value. If there are no such values, the zero indicator is identically false eventually and has period 1. In particular the lcm from the zero indicator is a lower bound on the deficit period.

For example, when all maximizing supports have strict slack outside them and the distinct \(d_I\)'s form a divisibility antichain of odd integers, the two period bounds agree. This yields the **least** eventual deficit period in that case, without assuming the maximizing population is unique.

## The integer-mass lemma

The stationary equations are rational: \(\lambda\) is rational since some continuous maximizer of minimal support has strictly negative curvature on the zero-sum tangent space, and hence solves a nonsingular rational stationary system on that support. Zero curvature would allow moving a positive-support optimizer to the boundary without loss, contradicting minimal support.

For each type \((I,J)\), the relevant integer kernel contains a strictly positive vector \(v\) on \(I\): approximate the interior real point in the rational stationary affine subspace by a rational point and clear its denominators. The same holds for \((I,I)\). Put \(N=\mathbf1^{\mathsf T}v>0\). By the definition of the integer-kernel gcd \(d\), the total masses of the integer kernel are exactly \(d\mathbb Z\), allowing negative coordinates. For each residue of \(d\mathbb Z\bmod N\), choose a kernel vector \(z\) with total mass in that residue. Then at every sufficiently large \(n\in d\mathbb Z\), some \(z+\ell v\) has mass \(n\) and all coordinates positive and growing linearly in \(n\). Conversely any integral population in the kernel has total mass divisible by \(d\).

This argument also distinguishes the lattice index from the denominator of a single rational population. For an abstract example, the maximizing equation \(2x_1-4x_2-6x_3=0\) gives masses \(3x_2+4x_3\), so \(d=1\) even though the particular interior vector \((5,1,1)/7\) has denominator seven. Flat directions can change the clock.

## Zero loss and the least period of its indicator

If an actual board attains \(\lambda n^2\), its population attains the ray ceiling, and on its positive support \(I\) the first variation gives \(W_Ix=\lambda n\mathbf1_I\). Necessarily \(d_I\mid n\). Conversely the mass lemma for \((I,I)\) gives large populations at every sufficiently large multiple of \(d_I\), with ray value exactly \(\lambda n^2\) by dotting the stationary equation with \(x\). At odd orders the Pfaffian lift realizes the entire ray value, because all occupied populations grow.

Only the odd divisors matter when \(n=2k+1\). Modulo their common lcm, a single change of origin in \(k\) makes their zero classes precisely the ordinary multiples of each \(d\in\mathcal D\). If \(t\) is any period of this union, both its invariance under addition of \(t\) and its containing all multiples of \(d\) imply that it contains all multiples of \(\gcd(d,t)\). In particular some \(d'\in\mathcal D\) divides \(\gcd(d,t)\). The divisibility antichain property forces \(d'=d\), and hence \(d\mid t\). This proves exactness of the indicator period.

## Upgrade one cloning increment to an entire progression

The actual optimum is within \(O(1)\) of \(\lambda n^2\) uniformly over odd \(n\): round a fixed maximizing population within its support, then lift it. Since the signed objective is fixed, an optimal board therefore contains only \(O(1)\) misoriented positive-weight comparisons relative to its own ray ceiling. A seed on any ray of growing size can be chosen away from all these defects.

For every sufficiently large optimal board there is a type \((I,J)\) for which every ray in \(I\) has a clean seed and the entire board population is supported in \(J\). Otherwise take a counterexample sequence and let its normalized populations tend to \(p_*\). The positive rays of \(p_*\) all grow. A ray with strict first-variation slack cannot be occupied eventually: moving even one vertex from it to a positive ray would improve its ray value by order \(n\), contradicting the upper bound \(\lambda n^2\) and the \(O(1)\) closeness of the original board. Thus the type of \(p_*\) works for the sequence, a contradiction.

Now let \(L=\operatorname{lcm}_{(I,J)}d_{I,J}\). For each sufficiently large integer \(\ell\), the mass lemma supplies a positive integral kernel vector \(z\) of mass \(L\ell\) for **every** type. Add \(2z\) using the clean antipodal clone pairs on the rays in \(I\). An old vertex sees opposite arrows to the two members of each pair; the seed comparison is compensated by the arrow within the pair. Interactions between new pairs use the balanced four-edge pattern and all nonzero seams maximize the signed objective. Thus no new paid defect occurs. Because the old population is supported in \(J\), the kernel equations give precisely the increment
\[
 (x+2z)^{\mathsf T}W(x+2z)-x^{\mathsf T}Wx
 =\lambda\bigl((n+2L\ell)^2-n^2\bigr).
\]
For each such step \(2L\ell\) the actual deficit is nonincreasing on every odd-order residue for sufficiently large \(n\). It lies on a fixed rational grid and is bounded below, so each step is an eventual period. Taking two consecutive sufficiently large \(\ell\)'s gives eventual period \(L\) in \(k\), by the gcd rule for eventual periods.

The denominator of a chosen positive ray vector is thus sufficient but not fundamental. The clock sees the image of the stationary **integer lattice** under total mass, with tight sets controlling extension and actual supports controlling exact zero loss.
