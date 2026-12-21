# With freely chosen directions, one lost transvection costs exactly d+1

Work over F₂ in dimension d≥3. A probe asks if X commutes with the transvection I+uφ, where u≠0, φ≠0 and φ(u)=0. The bank is fixed, probes are distinct, and one arbitrary probe may be erased. The exact budget is d+1, as opposed to ceil(4d/3) for probes restricted to E_ij in a common basis.

For the lower bound, any m<d surviving probes leave a nonzero rank-one nonscalar matrix X=vψ that commutes with them all: take v in the intersection of the kernels of the m covectors, and ψ annihilating the span of the m directions. Both products of X with each uφ are zero. Thus d surviving probes are necessary.

For the upper bound use the d cyclic probes u_i=e_i and φ_i=e_{i+1}*, with cyclic indexing, and add u_*=e₁+⋯+e_d and φ_*=e₁*+e₂*. Each is a valid distinct transvection. Commuting with uφ forces Xu=λu and φX=λφ for the same scalar λ, since the equality is (Xu)φ=u(φX).

If the added probe is lost, the cyclic coordinate probes make each e_i an eigenvector and equate the eigenvalues around the cycle. If a coordinate probe i is lost, the surviving directions e_j (j≠i) and u_* constitute a basis. For every remaining coordinate probe, φ_j(u_*)=1, so its eigenvalue must equal the eigenvalue of u_*. The unknown is therefore scalar again. This works without feedback and with no repeated probe.

The useful mark is a single extra direction visible to *every* old covector, not another coordinate edge. Any deleted coordinate formerly isolated a local row or column. The all-ones direction instead becomes part of the surviving basis and ties every retained eigenvalue together. This is a finite scalar-certification result, not a Tate-conjecture deduction.
