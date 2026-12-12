# Disjoint Paley flips: the matching index and its first genus-two correction

The [fixed-spine local quotient](https://github.com/eliottcassidy2000/math/blob/bd5a6497c78ed638e1fd48126ccda87f589ca7f2/05-knowledge/results/nemenyi_paley_tiling_ball_semilinear_quartet_orbits_20261212.md) reduces the problem of counting disjoint k-flip endpoints to the Paley group acting on k-matchings, for k≤floor((q+1)/4). Every such class occurs in every fixed Hamilton spine through the center. Here is an all-k orbit formula, with an explicit Frobenius correction on the first shell where a symmetry can permute the flipped edges. This uses the [archive matching inventory](https://github.com/eliottcassidy2000/math/blob/ae5f6ae3e3c122c534a7d2d085b260856694f2e8/05-knowledge/results/rotation_owners_spectrum_20261020e/README.md) as a contrast: paths multiply after a local end-edge correction, while orbit matchings multiply after cycles of each equal length are paired.

## All sizes in the local range

Let c_l(g) count vertex cycles of length l for g in the Paley automorphism group G, q≡3 mod 4. All these lengths are odd. The exact generating polynomial for matching orbits is
\[
\frac1{|G|}\sum_{g\in G}\prod_{l\ge1}\sum_{j=0}^{\lfloor c_l(g)/2\rfloor}
\frac{c_l(g)!}{(c_l(g)-2j)!2^j j!}\,l^j z^{lj}.
\]
Take coefficients only in the certified range if interpreting the result as distinct unlabeled tournament endpoints. The orbit polynomial itself is valid at every k.

Proof: the partner map of a matching is an involution on its covered vertices and commutes with g when the matching is fixed. Its domain is a union of cycles, and it takes each covered orbit onto another orbit of equal length. It cannot take an orbit to itself, because a commuting map on that orbit is a shift and no nonidentity shift on an odd cycle is an involution. Pairing 2j of the c_l distinct cycles costs the ordinary partial matching number, and choosing an equivariant identification of each pair gives l choices. Each pair uses l edges. Burnside proves the formula. Equivalently, the needed cycle counts are recovered from the fixed-point counts of powers by Möbius inversion, with no matching enumeration.

At a prime p≥11 only a slope of order three contributes a nonidentity correction at k=3. Each such affine map has one fixed vertex and (p−1)/3 cycles of length three. The total number is
\[
\frac{15\binom p6+6p\,\mathbf1_{p\equiv1\pmod3}\binom{(p-1)/3}2}{\binom p2},
\]
where the second term is omitted if p≠1 mod 3. Order 1+1+1, 1+2, 3 edge orbits do not all occur: the group is odd and at a prime its nonidentity action on edges is free. At q=27, the nonidentity terms are 26 translations with nine 3-cycles, and 234 semilinear maps with eight 3-cycles and three fixed points (the norm-one, solvable case with each nonzero Frobenius part). There are no other length-one or length-three contributions for k=3. The counts at q=11,19,27 are **126, 2390, 4238**. Direct enumeration took one edge to 0→1, minimized over the three choices of that edge and the f powers of Frobenius, and recovered those counts from 378, 7140 and 37950 normalized matchings, respectively.

## What the nonidentity correction can see at a prime

Suppose p≡7 mod 12 with p≥19. In coordinates centered at the unique fixed point, a rotation has form x↦ωx, ω³=1≠ω. A fixed matching has a sextet of endpoints formed by two vertex cycles. Its branch polynomial is
\[
f(x)=(x^3-u)(x^3-v)
\]
for distinct nonzero cubes u,v, and all three offsets between the cycles give the same unmarked Frobenius datum. Every such sextet has a cyclic-triangle count congruent to 2 mod 3: the two 3-cycles of vertices themselves induce cyclic tournaments, and all other triples have orbit size three. Accordingly the arithmetic Burnside correction in any joint bin of triangle count and genus-two polynomial can be evaluated over unordered pairs of nonzero cubes, counting each qualifying pair with weight 6p. The identity term in that bin remains 15 times the number of qualifying sextets.

In that correction there are only two polynomial shapes. Choose c in F_p with c³=uv.

* If uv is a square, c is a square. Take λ²=c and d=λ³. Put x=λz and y=dw, obtaining w²=z⁶−bz³+1 with b=(u+v)/d. The two elliptic quotients have equations
\[
V^2=(t+2)(t^3-3t-b),\qquad V^2=(t-2)(t^3-3t-b).
\]
Indeed t=z+1/z and V=w(z±1)/z² are invariant under the complementary involutions (z,w)↦(1/z,±w/z³). Their quotient genera are one; the quartics are squarefree because b²≠4. The two degree-two quotients split the rational Tate module into complementary eigenspaces for the first involution τ, since the hyperelliptic involution acts as minus the identity. The order-three action ρ conjugated by τ is ρ⁻¹. There are no ρ-invariants: its quotient in coordinates z³,w has genus zero. Therefore ρ−ρ⁻¹ is invertible on the rational Tate module and exchanges the two τ-eigenspaces. It commutes with Frobenius, proving that the two elliptic factors have the same Frobenius polynomial. The genus-two polynomial is a square over the base field.
* If uv is not a square, use the involution (x,y)↦(c/x,√(uv)y/x³) over F_{p²}. Base Frobenius exchanges its eigenspaces since it negates the square root (the Galois conjugate involution is its product with the hyperelliptic involution). Thus its characteristic polynomial is **even**: it is det(X²I−F² restricted to one eigenspace), a substitution into one degree-two elliptic polynomial over F_{p²}. Every odd-extension trace vanishes. In particular this vanishing can also be read without any cohomology: x↦c/x cancels the nonzero-x summands, the x=0 term is −1, and there are two points at infinity.

The decomposition is for rotation-fixed matchings contributing to the correction, not for all six-cards. It complements the broader [even-extension sign collisions](https://github.com/eliottcassidy2000/math/blob/cd2c00109e43a0f63cbcd20d438d7e0bb4ad33a6/05-knowledge/results/cauchy_paley_even_frobenius_exact_sign_fiber_20261212.md), and does not recover the marked integral torsion.

## Replays

For primes 7, 19, 31, 43, 67, 79, 103, 127, 139, 163, direct character sums on all 4,596 unordered pairs of nonzero cubes verified the nonsquare zero traces and the two elliptic quotient trace sum in the square sector. At 19 the fifteen cube pairs give nine zero traces and six traces −8. Each contributes 6p fixed configurations to the Burnside numerator before division by |G|. At 19 the correction is therefore ten extra types above the identity term: six of trace 0 and four of trace −8.
