# The terminal digit drops, and the valuation test works at every output precision

The [primitive valuation descent](https://github.com/eliottcassidy2000/math/blob/33bca51beb92c42713e05cc3583259f3f5877f7a/research/rule90_near_sharp_zero_clock_recognition_primitive_valuation_descent_20261214.md) gave sufficient precision D+1 at odd primes for recognizing zero seeds. [Lagrange's two-slot terminal check](https://github.com/eliottcassidy2000/abstract-structures/blob/073dc802e9459c0e7eac38a8c102933b02f02909/abstract-concepts/rule90-zero-clock-kummer-half-integral-terminal-bound.md) removes the extra digit at two. That check is really the cyclotomic seam at conductor p. It removes the extra digit in every odd characteristic and gives a filtered, not merely mod-p, result.

Let D=p^s. On an unramified tame factor assume the augmentation of U is zero modulo p and σ(U)=U^p modulo p^r. For every e≥1 the following suffice for U≡0 modulo p^e:

- p odd and s≥1: r=eD.
- p=2 and s≥2: r=(e+1/2)D.
- s=1 at either prime: r=eD also works.

These are sufficient precision bounds, not general sharpness claims. At e=1 the odd result improves D+1 to D and the binary one recovers 3D/2. The bounds concern one retained integral lift over all tested precisions.

## First force a coarse valuation on the top chart

The augmentation is zero mod p^r. The s=1 case follows immediately from the conductor-p seam: evaluating at ζ_p gives U(ζ_p)^p primitive valuation at least r(p−1)+1 because σ(U) is the augmentation and is divisible by p^r. Thus the primitive valuation of U is at least ceil((ep(p−1)+1)/p)=e(p−1)+1. This and the augmentation imply p^e-divisibility by gluing.

Now s≥2. The [budgeted seam test](https://github.com/eliottcassidy2000/math/blob/b4515cac7aff6a622df1de9cc0eef6f21017fffb/research/rule90_clock_exact_lower_kernel_precision_and_shorter_zero_recognition_20261214.md) at width E=D/p forces the lower projection to be p^(e+1)-divisible: (e+1)E+(E−1)/(p−1) is no larger than either stated r. In a degree <D representative write U=(J^E−1)Q+p^(e+1)A, with deg Q<D−E and deg A<E.

If U is not divisible by p^e, let t≤e−1 be the least coefficient valuation of Q, and decompose p^−t Q in powers of J−1. The lowest unit index d<D−E determines its primitive valuation, since nonunit coefficients add at least a full ramification degree. For x=U(ζ_D) the first summand therefore has valuation t+(E+d)/(D−E)<e−1+p/(p−1), while the second has valuation ≥e+1. So v_p(x)<e−1+p/(p−1). Also x^D≡0 mod p^r.

Use the Galois-ratio descent from the linked proof, with base conductor p at odd primes or four at two. If the width is already that conductor, use its valuation group directly. Otherwise put a=1 or 2 respectively and M=D/p^a; the near-root and averaging argument works provided r−M v_p(x)−(s−a)>max(1,s−a). The displayed valuation upper bound and the stated r give this inequality in both regimes, already in the smallest applicable widths (D≥9 odd, D≥8 binary). Consequently v_p(x) lies in (1/(p−1))Z at odd p and (1/2)Z at two. The strict upper bound and x^D≡0 now force v_p(x)=r/D, exactly e or e+1/2.

## Reject the boundary on the p-clock

Project U to the p-clock, with augmentation a₀ and primitive value y=U(ζ_p). The iterated relation at ζ_D gives x^(D/p) ≡ φ^(s−1)(y) mod p^r, where φ is coefficient Frobenius acting trivially on the fixed chosen primitive root ζ_p in this evaluation. The power has exact valuation r/p<r, so v_p(y)=r/p. For the residual Δ=σ(U_p)−U_p^p on the p-clock, the two components are

    Δ₀=φ(a₀)−a₀^p,    Δ₁=φ(a₀)−y^p.

Their difference has valuation exactly r: the a₀ term has valuation ≥pr and y^p has valuation r. But Δ divisible by p^r in the p-clock ring requires the two divided components to agree mod ζ_p−1. Their difference would then have valuation at least r+1/(p−1), a contradiction. This is the missing last seam digit; for p=2 it is exactly the odd-coefficient check on the two-slot clock.

This controls the integral precision of the approximate local comparison, and not global arithmetic descent or the prime wall.
