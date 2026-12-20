# Three commuting double pencils cannot fit on a Weierstrass cubic

A [degree-four point has at most two nonprimitive rational pencils](https://github.com/eliottcassidy2000/math/blob/443797eee059974d92bc7380e4b90a08e1d77594/research/erdos-bsd-pencil-degree-four-sharp-two-exceptions.md). The same bound on **relative-degree-two pencils** holds in every degree when the coordinate field is abelian. More generally, three of their associated involutions cannot commute pairwise even in a nonabelian coordinate field.

Let F=Q(x,y) for P=(x,y) on y²=x³+Ax+B. For a double pencil z=a x+b y, F/Q(z) is quadratic, with involution σ. The nonzero displacement Δ=σP−P is parallel to the rational direction (b,−a). Distinct pencils give distinct directions. Now suppose there are three such commuting involutions σ_i. Commutativity gives
```
   (σ_i−1)Δ_j = (σ_j−1)Δ_i .
```
The left and right sides lie in distinct rational lines, so both vanish. Thus each Δ_j is unchanged by every other involution. The eight points P+∑_(i in S)Δ_i, for S⊆{1,2,3}, are actual conjugates and lie on the same cubic. This is an additive cube of named directions, not just an abstract cube of Galois labels.

Take the third mixed finite difference of the cubic equation along these three displacements. For the defining polynomial y²−x³−Ax−B the result is −6 Δ_(1,x) Δ_(2,x) Δ_(3,x). It must vanish, so one direction is vertical. For that vertical vector v and any other displacement w, the second mixed difference is 2 v_y w_y, since the vertical move leaves the entire x-polynomial unchanged. It must vanish too. The other two directions are both horizontal, contradicting their distinctness.

Hence an abelian coordinate field has at most **two double directions**; by the [Vieta harmonic-graph proof](https://github.com/eliottcassidy2000/math/blob/67dead462e304ce657bdba837b35514ce2471286/research/nemenyi-bsd-cubic-pencil-one-exceptional-triple-direction.md) it also has at most one triple direction. For multiquadratic fields there are no triple directions, so **any three distinct rational pencils contain a primitive one in every multiquadratic degree**, not just at degree four. For equal weights on K≥2 pencils in a multiquadratic field of degree D, the harmonic prime-field mass therefore cannot exceed (1+2/K)/D, on the assumption of the same-point sector inequalities. The two exceptions really occur in the biquadratic example (sqrt(2),sqrt(3)) on y²=x³−2x+3.

The distinction between the abstract involution cube and its additive realization parallels the [integral alternating-box comparison](https://github.com/eliottcassidy2000/math/blob/e244be39194777aa5b37998eeb1b81ba4d47b55d/research/euler-octahedral-integral-gluing-higher-shores.md): the mixed differences become decisive only after the displacements themselves carry the named rational directions. No global creation of a support point is inferred from this test.
