# The second metacyclic clock rung retains an exact affine subgroup

Continue the [second ordinary Aut center calculation](shannon-recaman-metacyclic-clock-second-aut-center-exact.md). Use its first successor B, cyclic center Z of order p^l, l=n−k+1, and B_ab=D×Z/Z_1, with D cyclic of order (p−1)p^(k−1) and Z_1 the order-p subgroup of Z. Write m=min(k−1,l). The entire centralizer of Inn(B) inside Aut(B), not just the center, is
```
C_(p^m) ⋊ (1+p Z/p^l),
```
with the second factor acting on the first by multiplication reduced modulo p^m. Its order is p^(m+l−1), its commutator group has order p^(m−1), and its nilpotency class is exactly m. In particular a short surviving center does not imply that only a short abelian register remains at that rung.

## Proof

Commuting with all inner automorphisms is equivalent to inducing identity on B/Z: for each g, the conjugate of c_g under an automorphism β is c_(β(g)). Hence β(g)=gχ(g) for a homomorphism χ:B→Z. Every such endomorphism already acts trivially on B/Z, and it is invertible if and only if its restriction to Z is invertible (apply the kernel test, then finiteness).

The homomorphism χ factors through B_ab. On D it is determined by sending a generator of its p-part to any element of Z[p^(k−1)]; its prime-to-p part maps trivially. On Z it sends a chosen generator z to z^(c−1), where c≡1 mod p since χ kills Z_1=[B,B]∩Z. Every such c is a unit modulo p^l, so there are no further invertibility conditions. Taking composition in these coordinates gives c multiplied by c' and the shift coordinate s+c s'. This proves the semidirect description.

For l≥2 (as here), the scaling subgroup has an element c=1+p, and all its differences c−1 are divisible by p. Thus the mixed commutators are precisely p times the shift subgroup, and each further lower-central step multiplies that subgroup by p once more. The class is m, including the abelian case m=1.

Although the center of Aut(B) can already vanish, this m-step nilpotent subgroup still exists because the extra automorphisms include central shifts that are not themselves central in Aut(B). The distinction mirrors the Recamán register: checking the centered scalar alone does not read how the shift interacts with the next choice. This describes an actual marked subgroup in the second ordinary successor, not a recurrence for the full tower.
