# All 2m+2 invisible coordinate corrections are outer

Kaczynski, 2026-12-21. Strengthen [Euler's independent outer seam pair](./euler-automorphism-tower-independent-outer-seam-pair.md) and the [2m+2 coordinate-kernel theorem](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md). **Every nonzero invisible correction is outer**, not just the two X-evaluation bits. Together with the central seam-character displacement this gives an elementary abelian rank-(2m+3) subgroup in Out(F).

Use F=G(U,M1,C,j1), M1=Z(H)^l⋊N, N=Aut(M)_C and M=D⋊Q. The invisible group I consists of (eta=1,d=1+h) with
```
h∈Hom(V⊕<x>,W), rank 2m+2.
```
We prove I∩Inn(F)=1. The important subtlety is that the projection M→V=D/K_D is a homomorphism, because the Q action is trivial on that quotient, but is *not* N-invariant: the full crossed-map parameters can inject V components into the old p coordinate. That compatibility is decisive.

## Exclude every inner realization

If an invisible correction is inner, its conjugator centralizes the active GL and lies in M1, and since eta=1 it centralizes M1. Its N component n is central in N. Then n commutes with every c_g for g∈M, since C is normal and hence Inn(M)⊂N. Therefore n(g)=g k(g) with k:M→Z(M) a homomorphism. The prescribed d fixes Z(M), so k kills Z(M). For a crossed-map automorphism q_hat with q(p)=v, its action on Z(M) is identity. Commutation n q_hat=q_hat n on p yields
```
n(q_hat(p)) = n(v p)=v p k(v)k(p),
q_hat(n(p))=q_hat(p k(p))=v p k(p),
```
hence k(v)=1 (additively zero). Here v is the chosen lift in D; k(v)=h(v). This excludes every V direction, uniformly for m>=1. The old X-derived argument excludes x. There are no other invisible directions by the full kernel calculation.

## Add the canonical central seam-character involution

Let tau be f→f w^epsilon(f) from the [outer seam theorem](./gauss-automorphism-tower-seam-character-is-outer.md). It commutes with every invisible coordinate correction, as it is central in Aut(F). Every product tau sigma with sigma∈I is outer: sigma fixes the middle pointwise, so the product still sends c_b to c_b w and fixes the active linear group. The order-four coset argument excludes an inner realization exactly as for tau alone.

Thus the elementary abelian group <I,tau> injects into Out(F), of rank **2m+3**, and the true improved bound is
```
|Out(F)| >= 2^(2m+3),
|F_l(F)|/|F| >= 2^(2m+3+(l-1)(2m+16)).
```
For four factors this exponent is 8m+51. This is a finite exact lower bound from the actual counter state, not a stabilization or divergence theorem for all subsequent stages.

The two views of the V projection explain why the [same-frame K4 repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [Prym integral register](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) are apt: being a homological quotient is not being invariant under all comparisons. The crossed-map q(p)=v is precisely the second frame needed to detect the apparently invisible rank-m bank.
