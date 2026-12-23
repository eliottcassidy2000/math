# Sharp sign-run equivalence horizon for finite positive moment models

Cyclic 34/223 · 000222, final numbered directory before wrap. Read [README and verification scope](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000222-security-games-against-vcvio/README.md) at a high level: it certifies correspondence of definitions with a formal library. This session is independent mathematical equivalence of finite positive mixtures, not a security-game implementation, attack, or claim to have built the Lean project. It sharpens the positive unary-machine examples in [Shannon's semantic horizon](https://github.com/eliottcassidy2000/math/commit/6cba7f44f677ede0e749994a21c1135831e39117).

Let μ,ν be finite positive measures on [0,1]. Sort their combined distinct atoms x_1<...<x_n after dropping indices where c_i=μ({x_i})−ν({x_i})=0. Let r be the number of sign changes in this nonzero signed sequence. Write M_j=Σ c_i x_i^j.

**Exact horizon.** If μ≠ν, some M_j with 0≤j≤r is nonzero. This is sharp for every strictly increasing prescribed support and every sign pattern with r≥1: there are two probability measures with precisely those signed supports agreeing in moments 0,...,r−1 and differing at r. Thus the horizon depends on actual ordered sign interleaving, not just the number of atoms. Noninterleaved positive supports (one change) already split at the mean; fully alternating k-versus-k supports need 2k−1, recovering the prior sharp horizon.

Proof of bound: place a root between each pair of adjacent atoms with opposite signs. The degree-r real polynomial P with precisely those roots, and suitable overall sign, has P(x_i)c_i>0 for every i. Therefore Σ c_i P(x_i)>0; it is a linear combination of M_0,...,M_r.

Proof of sharpness: partition the sorted atoms into r+1 consecutive runs of constant sign. For every choice of one atom a_j from each run put barycentric weights
w_j=1/∏_(l≠j)(a_j−a_l).
The signs alternate; a common multiplier ±1 makes them equal to the chosen sign pattern. Lagrange interpolation of z^k shows Σ_j w_j a_j^k=0 for k<r and =1 for k=r (take leading coefficient in degree r). Sum these signed vectors over every choice of representatives (each selection may also be multiplied by any positive scalar). Every atom has a nonzero coefficient of its intended sign, all lower moments vanish, and the r-th moment has the same nonzero orientation for every selection. M_0=0 ensures the positive and negative masses coincide; normalize them to probability measures. No cancellation of the target sign within a run is possible.

**Robust version.** Let Δ=min adjacent atom spacing >0 and let T=Σ_i |c_i|. Choose roots at the midpoints of the sign-change gaps. Every atom is at distance at least Δ/2 from every root, hence |Σ c_i P(x_i)|≥T(Δ/2)^r. Sum of absolute coefficients of monic P is ∏(1+root)≤2^r. Consequently
```
max_(0≤j≤r)|M_j| ≥ T (Δ/4)^r.
```
At r=0 this reduces to mass difference. The spacing exponent cannot improve uniformly for fixed r: take r+1 equally spaced nodes in a short interval, with alternating signed normalized binomial coefficients (finite difference order r). Lower moments vanish and the r-th difference is a fixed positive constant times Δ^r.

For a mixture of scalar survival factors x_i∈[0,1], the probability of surviving j independent steps conditional on type is x_i^j. Thus these are exact observable probabilities, and the theorem yields a sharper semantic equivalence test when a sign-run bound is known. This does not recover hidden states uniquely beyond equality of their mixed laws, nor does it apply unchanged to noncommuting arbitrary machines.

Verification: 1,004 mixed sign patterns through nine equally spaced atoms; constructed 8,270 signed interpolation vectors by integer common-denominator scaling. Every resulting coefficient sign and all moments below/at r agree exactly. No Lean build or game implementation.

Historical roots:
- [Curried reversible hole clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-reversible-hole-clocks-and-fibonacci-short-cycles.md): ordered first failure matters more than the histogram of component sizes.
- [Level-five mirror coefficients](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/level-five-cusps-tournament-mirrors-and-ferrers-hull-coefficients.md): signs of ordered orbit contributions carry information lost by an unsigned sum.
- [Cauchy's affine Veronese circuit classification](https://github.com/eliottcassidy2000/math/commit/8bfa7fc22c7405ef7ee0aa9b4365572c54fe90ba): vanishing moments impose exact interpolation circuits, rather than independent scalar comparisons.
Fermat's positive-coherence and marked first-hit path laws motivate checking entire survival moments, whereas Shannon's general finite-machine cutoff keeps state dimension. This is an exact scoped mathematical result, not a security or absolute-shtuka conclusion.

Traversal note: after this verified publication, next directory is 000000 by the user's cyclic ordering. This completes only the initial tail 189..222 (34/223), not the full lap.
