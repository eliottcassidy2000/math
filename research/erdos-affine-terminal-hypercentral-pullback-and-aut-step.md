# Ordinary Aut on the solvable corridor into AGL(1,p)

This follows the [prime circulant tournament exit](erdos-cm-torsion-tournament-rotation-and-aut-terminal-spectrum.md) and uses [Riemann's hypercentral residual lemma](https://github.com/eliottcassidy2000/math/blob/b4f05fd3055553804de08c868ca73e5466cb24b5/research/riemann-tower-nonperfect-quotient-outer-action-fence.md) in the cyclic, rather than perfect, residual case. Let p be odd and E=AGL(1,p).

**Corridor.** Every nonnilpotent finite G whose ordinary Aut tower reaches E can be written
```
G = C_p ⋊_rho B,  B finite nilpotent,  1 ≠ rho(B) ≤ F_p^×.
```
This is a necessary form, not an assertion that every such group reaches E. For every G of that form there is an exact one-step formula
```
Aut(G) ≅ E × Aut(B; rho),   Aut(B; rho)={β∈Aut(B): rho∘β=rho}.
```

To prove the necessity, compose the inner maps into E. Each image is subnormal in the next image (take images of the normal inner group at each step); the kernel, killed in finitely many central steps, lies in U=Z∞(G). The centerless quotient G/U of a nonnilpotent G is nontrivial and nonnilpotent. It is a quotient of the subnormal image in E. Any nonnilpotent subgroup of E contains the full translation subgroup C_p: otherwise it injects into the cyclic multiplier group. Any such subgroup has form C_p⋊C_d and is centerless, with every nontrivial normal subgroup containing C_p (commute an element of nontrivial multiplier with translations). Consequently its only nonnilpotent quotient is itself. This identifies G/U with C_p⋊C_d, d>1.

Let L=γ∞(G). The cited residual lemma gives [L,U]=1, so L is a central extension of the residual C_p of G/U. Thus L is abelian. The G-action on L factors through G/(LU)=C_d since both L and U centralize it. For a generator τ of that action, [L,G]=L says τ−1 is surjective, hence injective. On L∩U the same operator is nilpotent, since each commutator moves one term down the upper central series. Its restriction is also injective, so L∩U=1. Hence L=C_p. Now B=G/L is nilpotent. For a lift g of a generator of the cyclic complement in G/U, we have G=L·(U⟨g⟩). Any element of L∩U⟨g⟩ projects in G/U to both its translation group and its complement, so lies in L∩U=1. This gives the claimed semidirect product.

For the Aut formula, L is characteristic as γ∞(G). Every automorphism induces α∈F_p^× on L and β∈Aut(B), and the faithful scalar action at the image of rho forces rhoβ=rho. Conversely these pairs act on the chosen semidirect product. The remaining freedom is a crossed homomorphism B→C_p. On B_p it vanishes by commuting with an element of B_{p′} of nontrivial multiplier. On B_{p′} averaging shows it is a coboundary. Thus all freedom consists of conjugation by translations, giving the displayed direct product.

**Consequence.** Once the first step has occurred in this corridor, each further rung still capable of reaching E must be of the form E×A with A nilpotent. Equivalently the remaining dynamics live in a nilpotent group with a split cyclic quotient:
```
A ↦ Aut(C_(p−1) × A; projection to C_(p−1)).
```
If at any stage A becomes nonnilpotent, γ∞(E×A) has order >p. The original group then cannot belong to this basin by the necessity above. In fact **no nontrivial A can ever hit 1**. The marked stabilizer contains the factorwise copy of Aut(A). If this is trivial, then A is abelian (all inner automorphisms are trivial), and inversion shows A is elementary abelian of exponent at most two. Thus A=1 or C₂. In the latter case the stabilizer still contains a nontrivial shear from the even cyclic factor C_(p−1) to C₂, preserving the projection. This proves a decidability theorem for all nonnilpotent seeds: G hits E iff it is E or its first Aut is E. In the corridor the latter is equivalent to Aut(B;rho)=1, which in particular forces B to be abelian because all inner automorphisms of B preserve rho. This conclusion does not cover inputs that are still nilpotent before they first enter the corridor.

For B=C_(2^r), p=3 and rho the parity map, r=1 already gives S_3, r=2 reaches the fixed abstract type S_3×C_2 with a nontrivial center, and r=3 reaches S_3×C_2² and then S_3×AGL(2,2)=S_3×S_4, which cannot return. The second group operation is precisely where the marked rule and the unmarked rule diverge.

## The full basin at p=3 contains exactly six groups

At p=3, E=S₃. If a nonnilpotent precursor has Aut(B;rho)=1, then B is abelian by the preceding argument. Inversion preserves every map to C₂, so B is an elementary abelian 2-group. A nonzero linear functional on F₂^n has nontrivial stabilizer for every n≥2: fix its kernel pointwise and add a nonzero kernel vector to a complementary basis vector. Therefore B=C₂ and the original precursor was already S₃. Thus a nilpotent seed in the basin must eventually pass through a nilpotent group with Aut equal to S₃.

* The only nilpotent group with Aut=S₃ is V₄. Its nilpotent normal inners lie in C₃, hence are cyclic, so the group is abelian. Inversion is a central automorphism of every abelian group, and S₃ is centerless, so this inversion is the identity. The resulting elementary abelian 2-group has automorphism group GL(n,2), which has order 6 only at n=2.
* The only groups with Aut=V₄ are C₈ and C₁₂. First the group is nilpotent because G/Z(G)≤V₄ is nilpotent. If one Sylow factor P were nonabelian, Inn(P) would be noncyclic and embed into V₄, forcing p=2 and Inn(P)=Aut(P)=V₄, contrary to [Gaschütz's theorem on outer automorphisms of finite nonabelian p-groups](https://www.sciencedirect.com/science/article/pii/0021869366900457). Therefore the group is abelian and, by the opposite-shear argument in the trivial-terminal note, cyclic. The totient-four candidates are 5,8,10,12 and precisely the middle powers/compound cases 8 and 12 have unit group V₄.
* Any predecessor of a cyclic target is cyclic. The cyclic-unit test gives no predecessor for C₈, exactly C₁₃ and C₂₆ for C₁₂, and no predecessor for either C₁₃ or C₂₆ (for 26 the odd-prime candidate at exponent one would be 27; higher exponent would force the prime 13 and then fail).

So the entire basin is {S₃,V₄,C₈,C₁₂,C₁₃,C₂₆}, with depths 0,1,2,2,3,3. This uses a binary shear to rule out arbitrarily long nonnilpotent routes and a separate nilpotent-predecessor argument to close the basin. In particular S₃ cannot serve as the fixed halting exit either.

## Full classification at every odd prime

**Theorem.** For p≥5 all seeds reaching AGL(1,p) are precisely
```
C_p ⋊ C_d                 for d>1 dividing p−1;
(C_p ⋊ C_d) × C₂          for odd d>1 dividing p−1.
```
The action of C_d is faithful. AGL itself is the d=p−1 case; every other listed group reaches it in one step. Writing m for the odd part of p−1, the number of seeds including the terminal is τ(p−1)+τ(m)−2. For p=3 the six-group tree above is the full exception.

**Nonnilpotent seeds.** By the corridor argument only the terminal or a one-step precursor is possible, so Aut(B;rho)=1. This forces B abelian. In fact B is cyclic. If its q-primary component were noncyclic, its order-q subgroup would contain a nonzero element t killed by rho, whose image is cyclic. Choose a nonzero linear functional f:B/qB→F_q annihilating t; it exists because the q-rank is at least two. Then 1+t f is a nonidentity automorphism fixing rho: (t f)^2=0. Thus B=C_n, and if the image of rho has order d, its stabilizer is the kernel of the surjective unit reduction (Z/n)^×→(Z/d)^×. Triviality is equivalent to φ(n)=φ(d) with d|n. The prime-factor formula gives n=d or n=2d with d odd. In the latter case the extra C₂ splits off, as asserted. A faithful action through a cyclic subgroup of F_p^× of given order is unique up to changing the generator, so these are distinct groups.

**Nilpotent seeds.** Suppose some nilpotent P is followed by the first nonnilpotent rung Q in the basin. By the just-proved list, Q=C_p⋊C_n with multiplier image order d and central kernel K either trivial or C₂. A nilpotent normal subgroup of Q lies in C_p×K: any element with nontrivial multiplier forces the subgroup to contain C_p by normality and commutation with translations. In a nilpotent group containing C_p, every prime-to-p Sylow factor commutes with C_p and the Sylow p-factor acts trivially on it since |Aut(C_p)|=p−1. Thus Inn(P) embeds in the cyclic group C_p×K and P is abelian.

If K=1, inversion on P must be trivial because Aut(P)=Q is centerless. Then P=C₂^b, and GL(b,2) is perfect and nontrivial for b≥3 (elementary transvections generate and are three-index commutators). The only nonnilpotent solvable option is b=2, yielding S₃ and p=3.

If K=C₂, d is odd, so v₂(|Q|)=1 and its center has order 2. Decompose P into its characteristic primary components. Each nontrivial odd-primary component contributes its own nontrivial central inversion; there can be at most one. The scalar units on a component of exponent q^e contribute φ(q^e) central elements, forcing q=3,e=1. If that component has rank at least two, its diagonal signs alone contribute a subgroup of order four, impossible. Otherwise it contributes exactly C₂, so the 2-primary component must have odd automorphism order and no nontrivial inversion. It is therefore elementary abelian of rank at most one; the resulting Q would be abelian. If there is no odd-primary component, the same scalar bound forces the exponent of P to be at most four. Exponent two gives GL(b,2), whose center is trivial, not C₂. For exponent four, two C₄ summands give two independent sign changes. With one C₄ and at least one C₂, the shear adding twice the C₄ generator to a C₂ generator is an involution independent of the central inversion. Both cases again yield order divisible by four. Only C₄ itself remains, giving abelian Aut. Thus the central-kernel case never allows a nilpotent entrance.

This proves that no fixed finite menu of prime affine terminals can encode halting by basin membership. The prime order of the translation group is essential to the argument; composite translations and higher-dimensional affine groups are not covered.
