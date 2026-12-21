# A cross-prime residue makes the split-off counter nonabelian

[Kaczynski's cyclic permutation cover](https://github.com/eliottcassidy2000/math/blob/19f7684027b5f68e3a001fda68f9bc9cbb73c5f0/research/automorphism-tower-cyclic-permutation-cover-two-indecomposable-rungs.md) splits at the second ordinary Aut step. An odd composite rotation period has the same affine split, but the discarded factor need not be cyclic or even abelian. The cross-prime carry is exactly computable.

Let m|n be odd, D=C_m acting regularly on m points, Q=C_n acting through D, and P=S^m for a fixed complete nonabelian simple S. Write U_n=(Z/n)^× and U_m=(Z/m)^×, with natural surjection π. Then
```
Aut(P⋊Q) = P⋊(D⋊U_n),
Aut²(P⋊Q) = (P⋊Hol(D)) × B,
B = {η∈Aut(U_n): πη=π}.
```
The marked compatible-pair argument in the linked proof works for any cyclic D. D is characteristic in both Q'=D⋊U_n and Hol(D), as their derived group: inversion acts with difference −2, a unit on D. The action of an automorphism of Q' on U_n must be in B since Aut(D) is abelian. Conversely such an action is compatible. For the possible derivation δ:U_n→D, use central s=−1: comparison of δ(su) and δ(us) gives 2δ(u)=(1−u)δ(s), with u acting by its reduction. Since 2 is invertible, all derivations are principal; translation therefore removes the difference uniquely. This replaces the cyclic-multiplier-generator argument and yields Aut(Q')=Hol(D)×B. The induced automorphism on Hol(D) is conjugation by the first factor. Since Hol(D) is centerless and normalizes only itself in the symmetric permutation ambient (its derived group D is characteristic), this gives the asserted second rung. K=P⋊Hol(D) is complete by the same calculation with n=m.

## A single lifted prime, exact group of forgotten edits

For m=p^d·v with p odd, d≥2 and p∤v, lift only p to obtain n=p^r·v with r>d. The only primary component on which π has a kernel is the p-primary component of U_n:
```
C_(p^a) ⊕ W → C_(p^b) ⊕ W,
a=r−1, b=d−1, W=(U_v)_(p).
```
Put t=a−b=r−d. In this chart an element of B has the form
```
(x,w) ↦ (u x + ℓ(w), w),
u≡1 mod p^b,  ℓ∈Hom(W,p^b C_(p^a)).
```
Indeed equality after π forces the second component and the indicated congruence, and each such triangular map is invertible. The p-primary unit congruence group is cyclic of order p^t, acting on the Hom group by scalar multiplication. This gives the exact formula
```
B ≅ Hom(W,C_(p^t)) ⋊ C_(p^t)
```
where a generator acts by a unit of valuation b away from 1. If exp W=p^s (s=0 when W=0), B is nonabelian exactly when min(s,t)>b. In particular it is not enough to know the length of the lifted p-rail: the fixed other periods can supply a genuine noncommuting component even though they were not enlarged. This is analogous to keeping the shared prime marks in a Riesel wheel rather than reducing each lane with no cross information.

Example: m=3²·19=171 and n=3^r·19, r≥4. Here b=1 and W=C₉, so B=C₉⋊C_(3^(r−2)), with the cyclic factor acting by multiplication by a unit congruent to 1 mod 3 but not mod 9. Its commutator group has order 3. By contrast, for m=9 with the same lifted 3-rail, B is just cyclic. In both cases the second Aut visibly separates K; the new nonabelian readout does not provide a recurrent indecomposable tower. It identifies what the affine split can throw away, not a way to prevent the split.
