# One shared circle with three Gaussian factors

[Shannon's common-radius construction](./gauss-circle-chord-wedge-chan-pak-switching.md) gives, for every L, a one-path and a five-path four-vertex tournament using points of one integer circle in the same ordered octant and all congruent to (1,0) mod 2^L. Its product of the eight point denominators gives a radius bound of order 2^(16L) if the real intervals are fixed. The same eight-point effect needs only **three** shared Gaussian factors and radius O(2^(6L)). Every such configuration of eight distinct points has radius Ω(2^(2L)). The new construction keeps the differences between named positions rather than independently clearing eight denominators.

## The three factors

Put m=2^L. For a Gaussian integer z=b+ia, let N(z)=a²+b² and u=z/conjugate(z). This is a rational unit-circle rotation with denominator dividing N(z). Work with L≥2 (smaller L follow from L=2).

Modulo 7 the norm-one subgroup of F_49^× is cyclic of order eight. Choose a generator γ. Prescribe u₁≡γ, u₂≡γ and u₃≡γ⁴. These prescriptions are possible for z_i: z/conjugate(z)=z^(1−7) on F_49^× maps that group onto the subgroup of order eight, so pick nonzero z_i residues and lift both components by CRT. Impose also a_i≡0,b_i≡1 mod m. Choose fixed small real angles for u₁,u₂,u₃ near 3θ,−θ,δ, with θ>0 and 0<δ<θ/4 and 4θ+δ<π/4. Use sufficiently small separate angular intervals so that the inequalities below persist. These conditions can all be imposed with |a_i|,|b_i|≪m, b_i>0: each admissible CRT residue class has step 7m; take b_i in a sufficiently large fixed interval of length C m, then select a_i in the angular cone around the required slope (the slope interval has fixed positive length). Thus N(z_i)≪m² and N(z_i)≡1 mod m; their norms are nonzero modulo 7.

Use the four base rotations

    u₂^(-1),  u₁u₂,  u₁,  u₁/u₂.

Their angles are near θ,2θ,3θ,4θ, respectively; their residues are γ^(-1),γ²,γ,1, occupying four different projective directions modulo 7 since directions are exponents modulo 4. For each base the two choices of point are the base itself and the base times u₃. Those two positions are on opposite sheets modulo 7 but stay in the same disjoint ordered real angular interval. All eight lie in the *open* octant, and they are distinct.

Take the common integral radius R=N(z₁)N(z₂)N(z₃). Every above rotation word only has exponents −1,0,1, so its denominator divides R. As all rotations and R reduce to the identity mod m, their integral points reduce to (1,0) mod m. At 7 common scaling multiplies every determinant by R², so preserves the square/non-square orientation. The four independent paired choices therefore give the full switch orbit on the four projective directions. The [original p=7 calculation](./gauss-circle-chord-wedge-chan-pak-switching.md) shows this orbit has a transitive representative (one path) and a strong representative with five paths. Take the corresponding choice vectors, or choose one vertex switch from a transitive representative to a strong one. The name and real angular order of every slot stay fixed under the switch.

## Lower bound from the marked dyadic report

On any such common circle with all X≡1,Y≡0 mod m, the radius R is odd. If all x-coordinate points have the same reported orientation and lie in the stated octant, the branch is R≡±X mod 2^(2L−1): one of R−X and R+X has 2-adic valuation one, while their product is Y². Which factor has this valuation is determined by R mod 4, since X≡1 mod 4. Thus **all eight x-coordinates lie in one residue class mod 2^(2L−1)**. On the open octant x strictly decreases with angle, so the coordinates are distinct in the interval (R/√2,R). Their spread is at least 7·2^(2L−1), proving

    R > 7·2^(2L−1)/(1−1/√2).

In particular hiding L dyadic bits has a genuine quadratic radius cost; just growing the common denominator linearly in m cannot work. This does not prove the exponent 6 is optimal, nor does it settle path-count gaps. It is the literal distinction between an unlabeled chord and a marked modular determinant. The [two-slice chord theorem](./literal-radius-chord-two-slice-square-sum-stitch-floor.md), [first-25 arithmetic frame](./first-25-cyclic-class-clocks-exact-tournament-frame-cost.md), and [exact Platonic pole-stabilizer rank](./exponential-integral-platonic-pole-stabilizer-ranks.md) offer separate ways of detecting when coarse geometry has forgotten the marked move.
