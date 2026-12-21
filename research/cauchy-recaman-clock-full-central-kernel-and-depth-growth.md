# Full central kernel and strict second-rung growth of the interior Recamán clock

Take the interior clock H=C_(p^k)⋊C_(p^n) with odd p, 2≤k<n and action 1+p. Use [Shannon's exact normal form and second-center computation](https://github.com/eliottcassidy2000/math/blob/e45d5246debb0366f3323df13dfcdbde7711d07d/research/shannon-recaman-metacyclic-clock-second-aut-center-exact.md) for B=Aut(H). Write Z=Z(B)=C_(p^l), l=n−k+1, D=(Z/p^k)^×, and s=min(k−1,l). There is a natural normal kernel in the second Aut group with an exact structure:
\[
 C_{\operatorname{Aut}(B)}(\operatorname{Inn}(B))
 =\ker(\operatorname{Aut}(B)\longrightarrow\operatorname{Aut}(B/Z))
 \cong C_{p^s}\rtimes C_{p^{l-1}}.
\]
The second rail acts on the first via powers 1+p mod p^s. This kernel retains the two named rails even when the **center** of the second group is already trivial. Moreover
\[
 |\operatorname{Aut}(B)|/|B| \ \ge\ (p-1)p^{s-1}.
\]
Thus the second step is strictly growing in every interior case; centerless entry at that step does not mean the clock had already stabilized at the preceding rung.

## The entire kernel, rather than only its fixed part

The displayed kernel equality follows by conjugating inner maps: an automorphism γ fixes every inner map iff γ(g)Z=gZ for every g. **We do not assume the kernel is characteristic in the abstract second rung**; that assertion would require independent recognition of the inner image.

For γ in the kernel write γ(g)=gχ(g) with χ:B→Z a homomorphism. The restriction to B′ is trivial; Shannon's normal form gives B′=YU Z₁ and B_ab=D×Z/Z₁, with Z₁ the top order-p subgroup. Thus χ is arbitrary on the p-part of D with values in Z[p^(k−1)], is trivial on the prime-to-p part, and can act on a generator z of Z by sending γ(z)=z^c with c≡1 mod p. Conversely these assignments are homomorphisms by the abelianization formula. They induce identity modulo Z and are invertible on Z, so are automorphisms. Composition scales the D-shift by c, giving exactly the semidirect product above.

## The prime-to-p part and the growth bound

There is a (p−1)-subgroup of Aut(B) that scales Y by a Teichmüller unit a, preserves U and D, and sends z↦z^a. Take compatible reductions of the unique (p−1)-torsion subgroup of units modulo p^max(k,l). The generator relations hold: scaling Y scales the winding in [Y,U] by a, and scaling Z has precisely that same action on Z₁. All other relations commute with the scale, so these are automorphisms. Their images in Aut(B/Z) are distinct modulo Inn(B/Z). Indeed nonidentity a acts nontrivially on Z₁. If it were inner on B/Z, composing by an inverse inner automorphism would put it in the central kernel, whose elements fix Z₁, a contradiction.

The image of Aut(B) in Aut(B/Z) already contains the whole Inn(B/Z), of order |B/Z|, since B/Z is centerless. The Teichmüller subgroup increases its size by at least p−1. Multiplying by the kernel order p^(s+l−1) proves the ratio. This is a cross-term refinement of the [named tournament seam](../05-knowledge/results/chanpak_joint_move_squares_20261201/README.md): commuting marginals still leave a semidirect action on the two surviving directions. The bound does not assert a third-step center recurrence or a halting reduction.
