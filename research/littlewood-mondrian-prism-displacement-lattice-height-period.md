# A generic displacement tetrahedron must carry the exact prism height

Continue the [tetrahedral displacement test](https://github.com/eliottcassidy2000/math/commit/b794f90c0a550077920e09e7a4375efc884b0110) and the [fractional lattice rounding](https://github.com/eliottcassidy2000/abstract-structures/blob/26056d0f1b3a480c53f26a0964a8ae71ac94400b/concepts/tiling-geometry/square-hexagon-prisms-still-four-translations.md). If a genuinely vertical four-move dissection exists, its three displacement differences form a full-rank lattice Λ in three dimensions. Let the common height be H. Then:

**Either Λ contains a nonzero horizontal vector, or Λ contains the pure vertical vector (0,0,H).**

Thus a generic triple of differences with neither relation cannot be used. The statement is a necessary condition only.

## Proof

Use the reciprocal lattice convention Λ*={ξ: ξ·v is integral for all v∈Λ}. After translating the target by the first shift, each piece is moved by a vector in Λ. Its indicator integral against exp(−2πiξ·x) is unchanged for every ξ∈Λ*. Add the pieces. With ξ=(u,w), factor each prism integral into the planar base transform times the height-H interval transform. Arbitrary translations of the bases or axial intervals change only complex phases. As a result, at every ξ∈Λ* for which the interval transform is nonzero, the *absolute values* of the two base transforms agree at u.

They cannot agree at any sufficiently small nonzero u, uniformly in direction. After centering and dividing by the common area, both base transforms are real near zero and have quadratic term −2π² times the directional variance. If R is the hexagon circumradius, the variance is √3 R²/8 for the square and 5R²/24 for the hexagon, independent of direction. For the square use A/12 with A=3√3 R²/2. For the hexagon decompose into the six centroid triangles: on one triangle with vertices 0,a,b, the squared-radius mean is (|a|²+|b|²+a·b)/6=5R²/12, and symmetry divides this radial mean equally between axes. The two variances differ because 3√3>5. Consequently for 0<|u|<ε at a dual lattice point the interval factor vanishes, which implies Hw is an integer (in fact a nonzero integer).

Assume Λ has no nonzero horizontal vector. Then the horizontal projection G of Λ* is dense in the plane. Indeed a proper closed subgroup of the plane has a nontrivial character annihilating it; such a character on G would give a nonzero horizontal vector in the double dual Λ. Now the character χ(u,w)=Hw mod 1 vanishes whenever 0<|u|<ε. It also vanishes when u=0: add and subtract a fixed dual vector with small nonzero projection. Hence χ descends to a character of G, vanishing on its intersection with a neighborhood of zero. It must vanish on all of G. To see this directly, split any g∈G into N small parts by choosing a∈G very close to g/N; both a and g−(N−1)a can be made smaller than ε. Thus Hw is integral for every (u,w)∈Λ*. Duality now gives (0,0,H)∈Λ, as claimed.

This uses actual shifts, not period guesses from the two planar tilings. It is a Fourier version of retaining the right seam: near zero the square and hexagon have different chord second moments, so the interval factor must be responsible for any matching dual samples.
