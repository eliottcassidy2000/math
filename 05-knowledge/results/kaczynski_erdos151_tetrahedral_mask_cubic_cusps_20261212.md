# Six marked edges, two cubic cusps, and a ternary integral lift

This extends the [six-type weighted seam census](./shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md) and [Euler's physical theorem](./euler_erdos151_physical_two_level_seams_all_ratios_20261212.md). Their 64 two-level masks are assigned to the six chord bits of a *framed* tournament chart; the exact exceptional masks turn into two signs of one repeated cubic root. The comparison distinguishes a mask chart from the unmarked tournament moduli problem.

## 1. The marked tetrahedron and the two quotients

Use vertices 0,1,2,3. Put the single types b,c,f on spokes 01,02,03 and the double types a,d,e on the edges 12,23,13. Thus each term in the balanced seam formula uses the three edges of one face through 0: for instance bc+a min(b,c) uses face 012. The six binary choices are exactly the six independent edge flips of K4. Equivalently, append a fixed source (or sink) to the four comparison vertices to obtain a size-five chart with six undetermined chord bits. This identifies the labeled cube, not necessarily every archive quotient of its tilings.

The subgroup S3 fixing 0 acts on the mask by permuting the spokes and simultaneously permuting the opposite edges. The ordinary bit-mask action has 64,16,4 fixed masks at the identity, transposition, and three-cycle. Burnside gives (64+3·16+2·4)/6 = **20** reports. In contrast, the action on the *directions of the six arcs* has fixed counts 64,0,4: a transposition would reverse the edge joining the swapped vertices. That quotient has **12** reports. In particular no equivariant bijection of these two bare cubes exists, even allowing a nonlinear encoding.

One orientation bit restores an equivariant bijection. Keep a cyclic orientation of 1,2,3, make 0 a source as the reference, and reverse precisely the arcs marked by the six bits. Transport both the marked orientation and all the flips. The two sheets distinguish the sign of a permutation of the leaves; no sheet choice invariant under all S3 can remove the obstruction. Without the reference 0 even the sampler exceptions cannot descend: one heavy leaf-triangle edge and one heavy spoke are isomorphic as unmarked edge masks but have different sampling gaps.

## 2. The sampler's two exception families are the two signed cubic cusps

Let s=(s1,s2,s3) be the spoke bits, d=(d1,d2,d3) the leaf-triangle bits, r=sum(d), and x_i=3d_i-r. Set A=−sum_{i<j} x_i x_j and B=x_1 x_2 x_3. The monic depressed cubic with these roots is t³−At−B and
```
4 A³ − 27 B² = product_{i<j} (x_i − x_j)².
```
The ordinary convention t³+a t+b instead gives discriminant −4a³−27b²: the constant coefficient is squared.

With zero heavy spokes the enumeration has precisely two exceptional orbits: one heavy triangle edge and two heavy triangle edges. At r=1 the roots are (2,−1,−1), giving (A,B)=(3,2); at r=2 they are (1,1,−2), giving (3,−2). At r=0,3 they are all zero. Arbitrary two heights with difference h give (A,B)=(3h²,±2h³), hence 4A³=27B²=108h⁶. Complementing the triangle bits changes B to −B. Keeping A and forgetting B merges the two different sampling regimes (thresholds 4 and 2+√3); forgetting the marked spoke row also confuses genuine sampling failures with harmless cubes. The description is about the sampler's ability to fail as the height ratio rises; the physical optimum is unchanged on all two-level rays.

There is an exact Boolean degree statement. The indicator that a mask is exceptional is
```
prod_i (1−s_i) · (d1+d2+d3−d1d2−d1d3−d2d3).
```
It has unique multilinear degree **5**. Separating the two signs has degree **6**, since the indicator for exactly one heavy triangle edge is sum(d)−2 sum_{i<j}(d_i d_j)+3d1d2d3, and for exactly two it is sum_{i<j}(d_i d_j)−3d1d2d3. Multiplying either by the zero-spoke gate supplies a nonzero sixth-order coefficient. These are degrees in the marked six bits, not general adaptive query lower bounds.

## 3. Four to three: the quartic resolvent and the 27 ternary addresses

There are three perfect matchings of the four vertices. For quartic roots y1,...,y4 assign to matching ij|kl the value u=y_i y_j+y_k y_l. The three matching values transform by the actual quotient S4/V4≅S3. Each difference of two matching values factors, e.g.
```
u_(12|34) − u_(13|24) = (y1−y4)(y2−y3).
```
The other two pair differences account for the four remaining quartic root differences, so the *raw* matching discriminant is the quartic discriminant. On centering x_i=3u_i−sum(u), the same invariant is multiplied by 3^6: 4A³−27B²=3^6 Disc(quartic). For a monic integral quartic A,B are integral by symmetry. This is a geometric occurrence of the 4, 3, 27 coefficients, not a numerology equating a cubic coefficient with the Paley tournament.

The three ternary inputs do have a canonical interpretation as the 27 points of the additive space of F27, after choosing a basis. The centering map C=3I−J on Z³ has Smith factors 1,3,0 (unit entries and 2×2 minors all 0 or ±3); its image is the index-three sublattice of the sum-zero lattice with all coordinates congruent mod 3. Direct reduction sees only the diagonal line, collapsing the 27 addresses to three reports. The exact repair on addresses modulo common translation is the marked pair
```
(x1 mod 3, (x1−x2)/3 mod 3) = (−sum(u) mod 3, u1−u2 mod 3).
```
These two forms have kernel the translation diagonal, so they recover all **nine** translation classes. The quotient by translation is also available on the Paley tournament (translations preserve arcs), but this statement counts addresses and does not claim the cubic detects the Paley quadratic character.

## 4. Catalan-type unit gaps

The exact integer cusp 4A³=27B² has (A,B)=(3h²,2h³), h an integer: for B≠0 the double root is −3B/(2A), is rational, and is integral by the rational-root theorem for the monic cubic. The cubic with double root −h has simple root 2h. The all-zero case corresponds to h=0.

The unit-gap deformation 4A³−27B²=±1 has **no integer point even locally**: its left side mod 9 is 0,4, or 5. Both nearest nonzero absolute discriminants 4 occur, e.g. (A,B)=(±1,0). On the integral-root side the same gap has a geometric witness: for ordered distinct integral roots with gaps r,s>0 the discriminant is [rs(r+s)]², and centering imposes r≡s (mod 3). The first two positive discriminants for centered integral roots are 4 and 64, from (r,s)=(1,1),(2,2). In the exact image of C they are 2916 and 26244, from applying the 3^6 scale to the two smallest unrestricted gap products: 2 and 6. This is a constrained square–cube unit-gap result, not an extension of Mihăilescu's theorem to arbitrary powers.

## Archive routes

- [Oriented-matroid / root-polytope tournament dictionary](https://github.com/eliottcassidy2000/math/commit/3dacf5b0db2479a0ff966df31e8d1c1a04a281eb): separate orientation from undirected support before computing the quotient.
- [CM shared-modulus Smith read](https://github.com/eliottcassidy2000/math/commit/0b2c2616a9b85d08f727b445d5aa8a910af706f5): an integral overlap mark survives a coarse modular reduction.
- [Tournament deletion–contraction and flow/tension](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf): use the same marked graph under two different reads, rather than equate equal census numbers.
