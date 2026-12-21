# How often the fourth ramp port vanishes

The [Heisenberg ramp calculation](automorphism-tower-perfect-rotation-fourth-ramp-and-third-center.md) identifies the fourth Pythagorean slot with Δ=dr′−rd′ in R=Z/p^e. Here is the exact law of the hidden commutator, including all lower precision reads, and a sharp limitation on single-direction observers.

Fix a motion u=(d,r) and set s=min(v_p(d),v_p(r),e). Then v↦det(u,v) is an R-linear map with image p^s R and every fiber has p^(e+s) elements. Indeed one of u's entries has valuation s unless u=0, so the image has exactly that ideal; the equal fiber size follows by counting the homomorphism kernel. Hence two named ramp motions commute modulo p^k (1≤k≤e) with conditional probability p^−max(k−s,0) when the second is uniform. For an independently uniform first motion, P(s≥j)=p^−2j for j≤e, giving the exact unconditional law
```
P(p^k divides Δ) = (1+p^-1)p^-k − p^-(2k+1).
```
To see it, sum (1−p^-2)p^−2s p^(s−k) for 0≤s<k, then add p^−2k. In particular the exact probability of seeing a false zero at level k while missing a genuinely nonzero commutator is the displayed expression at k minus the same expression at e. This applies equally to uniform elements of the full Heisenberg subgroup because the freely chosen central intercept does not affect Δ.

## Two fixed probes are necessary and sufficient

Take a fixed list of motions t_1,...,t_j; read det(u,t_i) for the unknown u. These reads distinguish every u precisely when the t_i span R². Sufficiency follows from reading det against a basis. For necessity, if the reductions do not span F_p² choose a nonzero mod-p vector orthogonal to all of them for the determinant pairing, and multiply a lift by p^(e−1). This produces a nonzero motion indistinguishable from zero. A single probe loses information even if its full modular reading is retained. The two coordinate probes are the exact budget; this is a guarantee for fixed probes and arbitrary unknown named motion, not a bound on general adaptive tournament observations.

This makes the old Berggren separation-depth distinction quantitative in an actual Aut quotient: low-depth coincidence of named maps is not actual commutation. It also shows exactly what two additional marked comparisons recover, without treating an absolute value or an abelianized phase count as the signed fourth port.
