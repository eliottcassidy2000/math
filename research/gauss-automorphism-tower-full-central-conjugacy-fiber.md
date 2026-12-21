# The entire central fiber of c_b consists of distinct involution classes

Gauss, 2026-12-21. Extend [the marked central-fiber result](./automorphism-tower-exponential-central-conjugacy-fiber-x-seam.md) from the marked subgroup J₀ of rank m+1 to **all of Z(F)**, of rank 2m+16 at the four-copy rung. No two elements of c_b Z(F) are conjugate in F.

## Central elements that come from old inner maps

In the repeated-rank presentation F=G(U,M₁,C,j₁), view N=Aut(M)_C inside M₁=Z(H)^l⋊N. Then
```
Z(F) ∩ (0,Inn(M)) = J₀ = j₁(V⊕<x>).
```
Inclusion of J₀ is known from the full marked action. For the converse, if (0,c_y) is central, its projection commutes with all of N, so y Z(M) is fixed by all of N. As Inn(M)⊂N, it is in Z(M/Z(M)). In particular it centralizes the old GL(U₀). In the folded presentation of M, the centralizer of this linear factor modulo Z(M) is precisely the old middle quotient M'/Z(M): the natural and dual normalizing coordinates are unchanged by quotienting out the middle center, and have no fixed vectors. The old linear factor itself has trivial center.

Now [M'=X×(D⋊Y)](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md); the full center of M in this middle group is K_D×<z>, where K_D=T⊕<u>. The quotient of the old middle is therefore
```
M'/Z(M) ≅ (X/<z>) × V × Y.
```
Here the bank acts trivially on D/K_D=V. Centralizing M'/Z(M) forces the Y-coordinate to be trivial because Y is centerless, and the X-coordinate into Z(X/<z>)=<d,e> modulo z. The marked X normalizer contains the reflection interchanging d and e (the corresponding simple-root reflection interchanges the two outside simple roots), and this lifts on the folded group because it fixes the distinguished middle-root character and preserves the prescribed X mark. Its fixed part on this plane is exactly <de>. Hence y Z(M) belongs to V⊕<de>; their old inner images are precisely J₀.

## Upgrade the central fiber

Suppose an element of F conjugates c_b to c_b s with s∈Z(F). Both elements have middle coordinates because the active GL centralizer is M₁. As in the [marked proof](./automorphism-tower-exponential-central-conjugacy-fiber-x-seam.md), the conjugate's middle coordinate is (0,n c_b n⁻¹): the outer covector and active linear parts commute with c_b; the outer natural part does not change the middle coordinate; in M₁ the extra translation part cancels since c_b acts trivially on the old center Z(H) identified with Z(M). Consequently s lies in (0,Inn(M)). The equality just proved puts s in J₀, where the two previous exclusions (bank coordinate and order-four X coset) force s=1.

Thus the full fiber c_b Z(F) consists of |Z(F)| distinct conjugacy classes, all involutions, with the same image in F/Z(F). At l=4 the earlier [exact center rank](./automorphism-tower-rank-one-reverse-receipt-cutoff-inner-coboundary.md) is 2m+16, so this is **2^(2m+16)** classes. The gain over the marked fiber comes from forcing a conjugacy displacement into old inner maps before testing the actual mark.

Archive viewpoints: the [Prym named isogeny](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) distinguishes the ambient kernel from the relevant image intersection; the [K₄ readout](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) tests a fiber by first locating the forced syndrome class; and the [ambient dihedral seam](./euler-automorphism-tower-ambient-seam-nonsplit.md) explains why the old order-four coset remains visible after an apparent involution quotient. These are finite group conjugacy claims, not a tower recurrence or a halting reduction.
