# Every invisible correction in the actual marked lift is outer

Gauss, 2026-12-21. Extend [Euler's independent outer seam pair](./euler-automorphism-tower-independent-outer-seam-pair.md). The entire elementary abelian correction group K=Hom(E₀,W) injects into Out(F), not just the single X-to-z bit. The independent [invariant X-character transvection](./gauss-automorphism-tower-seam-character-is-outer.md) adds one more direction. Thus Out(F) contains an elementary abelian subgroup of rank **2m+3** in the arranged repeated-rank state.

## Inner realization would force a central automorphism one rung down

Let an invisible correction (1,I+h), h∈K, be conjugation by a∈F. It fixes the active GL(U) and the folded middle M₁ pointwise. By the [centralizer calculation](./automorphism-tower-six-copy-envelope-excludes-active-linear-factor.md), a lies in M₁, so a∈Z(M₁). Its projection n to N=Aut(M)_C is central in N. The old mark C is normal in M (the [marked-middle calculation](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md) computes [M,C] inside C), so N contains Inn(M). Since n commutes with all of Inn(M), c_(n(y))=c_y for all y∈M. In other words
```
n(y)=y f(y),   f:M→Z(M).
```
The map f is an ordinary homomorphism by centrality. It kills the derived subgroup and in particular the old X mark representative X=de. The action of a on C is the action of n (the external translations act trivially), so h(x)=0.

## The old-p probes force the entire bank contribution to vanish

For each v∈V, take the actual crossed-map automorphism Q_v of M used in the [rank-one reverse-receipt proof](./automorphism-tower-rank-one-reverse-receipt-cutoff-inner-coboundary.md). It fixes D and the old X factor, preserves C, fixes Z(M) pointwise, and sends the old base element p to vp. The crossed map vanishes on the auxiliary mark and is compatible with the inner folded presentation, so Q_v belongs to N. Since n centralizes Q_v, comparison at p gives
```
n Q_v(p) = n(vp) = vp f(v) f(p),
Q_v n(p) = Q_v(pf(p)) = vp f(p).
```
Thus f(v)=1 for every bank coordinate v. This forces h|V=0, and hence h=0. It uses the old-p probes individually, and works at m=1 as well as higher rank.

Finally the invariant-character transvection τ commutes with K because it is central in Aut(F). The order-four central-coset proof for τ also applies to τ(1,I+h) for every h: their actions on M₁ are indistinguishable, both sending (0,c_b) to (0,c_b c_X). Consequently K×<τ> intersects Inn(F) trivially. With l external copies the next group satisfies
```
|Z(F)^l ⋊ Aut(F)| / |F| ≥ 2^(2m+3) |Z(F)|^(l−1).
```
This is a bank-rank-dependent lower bound at one actual rung. It is not the exact order of Out(F), nor evidence that all these classes persist after another step.

The three named archive parallels are the [Prym integral gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) distinction between a kernel and the actual comparison, [K₄ syndrome repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) as a test for whether an apparent correction is genuine, and the [old-p receipt](./automorphism-tower-rank-one-reverse-receipt-cutoff-inner-coboundary.md) itself: independent probes used to kill a character cutoff at one rung can also detect hidden inner equivalence at the next.
