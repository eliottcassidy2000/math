# Joint finite height constraints for hidden MC3 ghosts

[Ramanujan's exact marginal modulus](https://github.com/eliottcassidy2000/math/blob/6dd96dc162a0c601b5315ad5512937b1adb8a7c2/research/ramanujan_witt_return_exact_hidden_ghost_modulus_20261215.md) describes one hidden ghost in an arbitrary finite return bank. [Heraclitus's omitted-prime example](https://github.com/eliottcassidy2000/math/blob/7b483ece4a69568ce6faca8b448a4a715a902384/research/heraclitus_witt_sparse_prime_power_returns_and_marked_ghost_criterion.md) shows why separate height guarantees do not settle a bank with unobserved prime rays. The exact finite joint projection has a simple rule: retain the congruence between marked ghosts on the same unobserved ray, even when that ray's intermediate sites are not marked. But checking that every small subpanel *can* meet a height cap is a different condition: already three marks can defeat every pairwise height test.

## Exact projection on finitely many named ghosts

Let A be a finite bank of positive return multipliers, with at least one integral signed necklace lift. The ghosts at indices divisible by any a in A are visible and fixed by the reports. Mark any finite set T of other positive indices and prescribe an integer x_i at each i∈T. A joint integral lift exists iff for each prime p and each p-ray u,up,up²,… with p∤u, the prescribed and observed values satisfy the following **consecutive pinned sites** test:
```
G(up^j) ≡ G(up^i) mod p^(i+1)       whenever i<j are successive pinned levels.
```
Here the pins are the marked hidden sites and the visible tail of that ray, if any. Equivalently: impose the marginal residues from first visible successors, and for any two marked indices up^i,up^j with i<j additionally impose agreement modulo p^(i+1). If the ray has a visible tail then the latter tests already follow from the marginal residues; they matter on rays that never become visible. Both formulations involve only finitely many new constraints for finite A,T: a prime that can lead a hidden site to visibility must divide an anchor, and a prime relating two marked sites divides their ratio.

Necessity follows by chaining the ordinary ghost congruences G(n)≡G(n/p) mod p^v_p(n); the weakest edge between levels i and j has precision i+1. For sufficiency, construct all unpinned values in increasing index order. For an unseen, unpinned n, impose its ordinary congruence with each predecessor n/p. Also, if the next pinned successor on the p-ray exists (a marked site or the first visible site), impose agreement with it at precision p^(v_p(n)+1). There are only finitely many primes relevant to these requests. Whenever both instructions are present for one prime, the predecessor already agreed with that successor at the weaker precision, or was itself a pin and the consecutive-pins test applies. Thus the constraints are consistent at that prime. Across primes the moduli are coprime, so CRT fills n. A pinned n agrees with its predecessor by construction or by the test for adjacent pins. This proves every ghost congruence; Möbius inversion produces an integral necklace and its visible ghosts recover the prescribed reports. No positivity of the resulting necklace is assumed.

The standard finite least-common-return theorem [for MC3 signed cycle data](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md) still supplies the initial lifting hypothesis from separate liftability and pairwise report agreement. The projection here is about additional named integer values, not another report compatibility test.

## Finite support when the reports have finite support

The projection proof initially gives an element of the completed necklace ring. With finite reports and finitely many marks, there is also a finite signed carrier. Let X₀ be a finite signed lift given by the LCM-projector construction. The difference from the completed solution lies in the common kernel. Let P_a be the integral least-length projector. Directly on a cycle C_s its s-mass survives at ghost n exactly when s divides lcm(a,n): the exponent of each prime is either deleted by a or must divide n. Thus
```
G_(P_a Z)(n)=G_Z(lcm(a,n)).
```
By expanding the finite operator Π_(a∈A)(1−P_a), its ghosts at the finitely many marked indices depend only on ghosts of the input at their LCMs with subfamilies of A. Truncate the completed kernel correction beyond the largest of those requested indices, then apply this projector. The resulting finite correction is in the common kernel, and its marked ghosts are unchanged. Adding back X₀ gives a finite lift. This is an existence bound in the named lengths, not a polynomial bit-complexity claim.

## Three marks defeat every pairwise height test

Use the single return F_7, with report X=3C_1+2C_3+C_9. This is an integral report and is its own lift, since 7 is coprime to all three lengths. Mark hidden indices 1,3,9. Their marginals mod 7 are respectively 3,2,4, read at visible successors 7,21,63. The 3-ray is unobserved, so the extra chain requires x_3≡x_1 mod 3 and x_9≡x_3 mod 9.

At absolute height 5 the three candidate sets are
```
x_1 ∈ {−4,3},    x_3 ∈ {−5,2},    x_9 ∈ {−3,4}.
```
Each pair can be held at height 5 in some full integral lift: take (−4,2) for indices 1,3; (3,−3) for 1,9; and (−5,4) for 3,9. The first two comparisons are modulo 3 and the last modulo 9. But the **only** compatible pair for 3,9 is (−5,4), which forces residue 1 mod 3 for x_1. Neither candidate for index 1 has that residue. Thus pairwise height 5 is not a joint bound.

The pair lifts are finite and explicit. Write K_s=7C_s−C_(7s) for s=1,3, so F_7 K_s=0. Then X−K₁ has marked ghosts (−4,2,11); X−K₃ has (3,−12,−3); and X+K₁−K₃ has (10,−5,4). This shows exactly which unbounded third mark each pair witness spends.

The least joint maximum here is exactly 10. Under height 9 the only additional candidate is x_3=9; it agrees modulo 9 with neither candidate for x_9. Under height 10 choose (10,−5,4), which satisfies the full projection and hence lifts. The same example can be checked by enumerating 1331 triples in [−5,5]^3, but the three marked congruences already show why it fails. The proof depends on sharing the integer choice x_3, not on the presence of a composite multiplier or an unverified global positivity assumption.

For [Project 11](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka), the workable analogue would retain both a marked coefficient and its shared congruence after the pivot, rather than conclude joint height from two-coordinate witnesses. This is an explicit test for the completed signed-necklace model, **not** identification of a Lean coefficient with a necklace ghost or a new Roth inequality.
