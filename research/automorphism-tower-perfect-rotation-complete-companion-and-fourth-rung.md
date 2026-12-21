# The ramp normalizer is complete; exact fourth-rung center and an actual three-register branch

Following the [third-rung ramp calculation](automorphism-tower-perfect-rotation-fourth-ramp-and-third-center.md) and Hadamard's [non-splitting refinement](https://github.com/eliottcassidy2000/math/blob/b276358207aca778ab2b425fd95afe82d170103a/research/hadamard-aut-rotating-core-next-complement-and-third-rung.md), take odd p, e≥2, T≥e, d=e−1 and m=p^e. The second group is C_(p^T)×J; the centerless companion J is the inverse image of the affine-ramp normalizer in Aut(I), I=PSL_m(F_q)^m.

## 1. The companion J is complete
I is the perfect residual of J since the outer quotient is solvable, so it is characteristic. J contains Inn(I) and C_J(I)=1, so Aut J embeds into Aut I as the normalizer of J; every normalizer element acts by conjugation on J. To compute that normalizer, pass to the outer wreath Ω wr Sym(m), Ω=D⋊(C_f×C_2) and D=C_m, where Jbar consists of tuples η_i=γ^iη_0 with γ∈D and arbitrary affine permutation. Its factor-permutation projection is Aff(Z/m), whose derived subgroup is the regular translations. Any normalizer permutation is therefore affine and already belongs to Jbar. Reduce to a pure base tuple (u_i).

Conjugating the unit translation shows that u_i u_(i−1)^(-1) modulo D is a constant c in Ω/D, so u_i≡c^i u_0 mod D. Conjugating pure affine inversion i↦−i then gives c^(2i) modulo D, which must be constant to belong to Jbar. Since c^m=1 and m odd, c=1. Thus u_i=b_i u_0 with b_i∈D. Conjugating a uniform graph involution now gives b_i² times a uniform chart (the latter inverts D). To lie in Jbar, b_i² must be an affine ramp, and squaring is an automorphism on D. Hence b_i itself is an affine ramp. The normalizer is exactly Jbar, as claimed. Consequently Aut J=J canonically by inner conjugation.

This is a genuine finite cutoff: the first change of perspective adds the ramp (the hidden fourth Pythagorean port), whereas the second change of perspective cannot add any higher-degree chart because the independent inversion detects it.

## 2. The third rung actually separates as J times a metabelian group
By Hadamard's triangular shear calculation and completeness of J, inner action on J_ab is trivial. Therefore the entire third ordinary group is
```
Aut³G = J × K,
K = E ⋊ U, E=(C_(p^d))², U=(Z/p^T)^×,
```
with U acting by scalar reduction modulo p^d. We recover Z(K)=C_(p^(T−d)). This center injects into K_ab=U via the expected nonsplit subgroup for d≥2.

The perfect residual of J×K is I because K is solvable. The centralizer of I is exactly K, so K is characteristic. Any automorphism of this direct product is triangular relative to K and J: its restriction to K is an automorphism, its quotient action is an automorphism of J, and the remaining cross map J→K has central image because the restriction to K is onto. Conversely each such map gives an automorphism. Because Aut J=J acts trivially on J_ab, the fourth ordinary group is exactly
```
Aut⁴G = J × (Hom(J_ab,ZK) ⋊ Aut K).
```
This uses an actual characteristic decomposition, not an artificial selector.

## 3. Full automorphism group of K
The derived subgroup of K is E, because inversion in U commutes to every shear. Let u generate cyclic U, acting by a generator of (Z/p^d)^× with u−1 invertible on E. Any automorphism of K acts on E by GL₂(Z/p^d) and sends u to t u^k with t∈E,k∈U(|U|). Preserving its conjugation action imposes k≡1 mod (p−1)p^(d−1); conversely each such exponent, each linear automorphism and each t is allowed. Indeed the full norm of t under u vanishes because u−1 is invertible and u has order dividing |U|. The choice of t is exactly a conjugation by a unique element in E. These exponent maps commute with all linear maps and all inner translations, so
```
Aut K ≅ AGL₂(Z/p^d) × R,
R={k∈(Z/p^(T−1))^× : k≡1 mod p^(d−1)}.
```
The prime-to-p part of the unit exponent k is fixed modulo p−1 and suppresses independently by CRT. For d≥2, R≅C_(p^(T−d)); for d=1, R≅U(Z/p^(T−1)). The affine group is centerless (commute with translations and inversion), acts trivially on ZK, and R acts by k on ZK.

Since (J_ab)_p=C_(p^d)², put b=min(d,T−d). We obtain a fully explicit fourth ordinary group:
```
Aut⁴ G ≅ J × AGL₂(Z/p^d) × (C_(p^b)² ⋊ R),
```
with R acting by scalar k modulo p^b. There is no additional cross map at this rung: the only new shears were the named Hom(J_ab,ZK).

## 4. Fourth actual center
For d=1, the scalar action of R on the two order-p coordinates is onto U(p), so those coordinates have no invariants and the center is C_(p^(T−2)) (trivial when T=2).

For d≥2, the exact two regimes are
```
T<2d:   Z(Aut⁴G) ≅ C_(p^(T−d))³,
T≥2d:   Z(Aut⁴G) ≅ C_(p^(T−d−1)) × C_(p^(d−1))².
```
Proof: in the first regime b=T−d≤d−1, so R acts trivially on both Hom rails and the entire three-factor block is abelian. In the second b=d, the scalar action of R on the two Hom rails has order p: its kernel has order p^(T−d−1) and its invariant vectors are precisely the multiples of p, giving the two length d−1 factors. Both other direct factors are centerless.

Thus an actual cyclic-center rail gives rise to **three central registers** after two additional ordinary Aut rungs, with a sharp cutoff T=2(e−1). This is the sort of 1→3 branching wanted for a ternary compiler. It is not yet a recursive update law or proof of universality: the fourth group has the further AGL₂ factor, and its new perfect residual may require more marks before taking another Aut.

## Archive dictionary
* The earlier {f,+,*,g} tetrahedron retains the mixed commutator; here independent affine inversion forces the ramp normalizer to close, and the scalar shear condition creates the exact three-register boundary.
* Pythagorean ternary trees give three children of one parent; the present branch is an actual cyclic-group splitting law with a different meaning, in which the three pieces are two named shear directions plus a surviving scalar factor.
* The Recamán first-hit distinction is T<2d versus T≥2d: equality starts a real coupling rather than an independent third block.
* The Ferrers marked-height picture now has an actual intrinsic transition from single asymmetric seam to two shear rails. The fourth ordinary group retains all three and its branch depends on precisely the same comparison of heights.
