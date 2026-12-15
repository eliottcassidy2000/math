# Truncating both Fourier charts creates a hidden square-zero seam

[Euler’s source crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6228279870c0761f81d35242af7377e3027a5215/sources/project11-truncated-point-versus-cyclotomic-overlap.md) distinguishes faithful integer-point congruence from the nilpotent Fourier overlap. There is a further exact failure: **even matching the whole seam at two truncated charts does not recover the truncated global row**. The surviving ambiguity is one copy of the same seam, with a canonical next-digit certificate.

## The hidden part and its generator

Fix p and j≥1. Set m=p^(j−1), A=T^m−1, B=1+T^m+⋯+T^((p−1)m), R=Z_p[T]/(AB), L=Z_p[T]/A, O=Z_p[T]/B and K=F_p[ε]/ε^m with ε=T−1. The [integral pullback](https://github.com/eliottcassidy2000/math/blob/041a117f55ff906d241c3b94489d78a0f92c9415/research/project11-repeated-prime-cyclotomic-seams-and-sharp-precision.md) gives 0→R→L⊕O→K→0. Modulo p^n, n≥1, this becomes

    0 → K → R/p^n → (L/p^n) ×_K (O/p^n) → 0.

The left map is the connecting map from K[p^n]=K. Explicitly write η_n=p^(n−1)B mod p^n; the injection is h↦η_n h(T), using any lift of a K-polynomial. The expression does not depend on the lift since A B=0 and pη_n=0. To check injectivity directly, use a representative h of degree<m with coefficients mod p: B repeats its coefficient block p times, so η_n h vanishes exactly when all coefficients do. On the old chart B=p and on the primitive chart B=0, so all these coefficients disappear from both reads.

Indeed any F of degree<pm has the unique monic division F=V+B W with deg V<(p−1)m and deg W<m. Its primitive component is V, and its old component is U=(V mod A)+p W. Thus the two truncated chart rows determine W only mod p^(n−1). The missing m-dimensional row is exactly the last p-digit of W, not another independent Fourier component.

Since B²=pB in R, the hidden ideal squares to zero. As n increases, every η_(n+1) reduces to zero mod p^n. Hence the hidden kernels are all nonzero with the same dimension m, but have **zero transition maps**. The compatible integral pullback is recovered in the inverse limit; it is not legitimate to identify each finite truncation with the pullback of finite truncations.

This square-zero extension of rings is nonsplit except for p=2,j=1,n=1. For n≥2 a section would send the class of T to T+η_n h, but the quotient relation p^(n−1)B(T)=0 would still evaluate to η_n: the correction is divisible by pη_n=0. For n=1 the quotient is F_p[ε]/ε^((p−1)m) and the source is F_p[ε]/ε^(pm). If (p−1)m>1, every preimage of ε has a unit linear term, so its ((p−1)m)-th power is nonzero. At length one the constants do give a section. This is a genuine integral extension, not just a choice of additive coordinates.

## The asymmetric repair is exactly a divided seam difference

Suppose two global candidates x,x' already agree in both charts mod p^n. Their difference has components p^n u in L and p^n v in O. The hidden K-coordinate of x−x' in R/p^n is precisely

    (u mod K) − (v mod K).

For example monic division says that its primitive polynomial has coefficients divisible by p^n, and after subtracting its old reduction the residual old component forces W=p^(n−1)(u−v mod A). Reduce the quotient modulo p to get the formula. The two quotients retain the same marked seam; independent endpoint heights do not supply it.

Read the old chart to p^(n+r) and the new chart to π^(e n+s), with e=(p−1)m and r,s≥0. Among candidate differences still invisible at those depths, the remaining hidden space is exactly

    K,                 if r=0;
    ε^s K,             if r≥1,

where ε^s K=0 for s≥m. In the first case any old quotient can supply any element of K even if the primitive read is exact. In the second case the old quotient is zero at the seam and the primitive quotient can supply exactly the indicated ideal. All such pairs of differences occur, since multiplying by p^n makes the *undivided* components automatically agree on K. This proves that to recover every globally truncated coefficient row one needs one additional p-digit on the old side and m uniformizer digits on the primitive side, independently; partial extra precision leaves a precisely located jet tail of dimension m−s.

## Duality and a single row with named translates

Give R the cyclic coefficient pairing, so the coefficient basis is orthonormal. For a ghost η_n h and any g in R/p^n, the pairing is exactly p^(n−1) times the standard coefficient pairing of h and g after both go to K=F_p[C_m]. Multiplication by B sums the corresponding coefficients over the p repeated blocks, and g modulo T^m−1 performs that sum. Thus the ghost’s annihilator is exactly (p,A), not merely the augmentation ideal. It pairs perfectly with the whole seam quotient K. This explicitly explains why value-at-one probes lose nilpotent directions even when point congruence itself is faithful.

If a comparison exposes multiplication by ε on this hidden submodule, one **fixed scalar row** is enough as an operator-valued read bank: take α(h)=[ε^(m−1)]h and read α(ε^i h) for 0≤i<m. These are exactly the Hasse coefficient reads in reverse order. Multiplication by ε is a length-m nilpotent chain, and fewer than m independent scalar outputs cannot recover an arbitrary seam. The one row does not make the m actual scalar tests free. It specifies a testable source interface: a marked cyclic vector with its nilpotent operator and one dual endpoint, not an unlawful unital ring map from K into Z/p^n.

## Scope against the released proof

[Euler’s pinned M04007/M32461 crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6228279870c0761f81d35242af7377e3027a5215/sources/project11-truncated-point-versus-cyclotomic-overlap.md) establishes an exact translated point congruence and a separate image defect bound, without identifying this cyclic action. The source-level next certificate would have to realize the two marked divided quotients or this nilpotent chain. Equality of ordinary point reductions, or equality of both fully truncated Fourier charts, is insufficient in this model. No new comparison in the released Lean source or global existence claim is asserted.

## Three archive draws

- [Transitive tournaments with logarithmic colored gluing torsion](https://github.com/eliottcassidy2000/math/blob/e859af322b7659fc4a8816b3400c09cfd8364534/research/transitive_tournament_logarithmic_colored_gluing_torsion_20261214.md): the ordinary Hamilton count misses a genuine square-zero layer. Here the two ordinary truncated charts similarly miss η_n K.
- [Period-14 parity Hasse jets](https://github.com/eliottcassidy2000/math/blob/e859af322b7659fc4a8816b3400c09cfd8364534/01-canon/theorems/THM-2043-period14-parity-hasse-jet-completeness.md): Hasse data can be complete for the stated local carrier but not a height proof. The one endpoint row is complete only when its marked nilpotent translates are carried along.
- [Three-axis ghost cube with a mixed dyadic carry](https://github.com/eliottcassidy2000/math/blob/e859af322b7659fc4a8816b3400c09cfd8364534/05-knowledge/results/absolute_ghost_hidden_dyadic_carry_three_axis_20261210.md): separately valid modular readouts conceal a mixed direction. Here the missing digit is a **difference after division on the two charts**, not a union of separate marginal precisions.
