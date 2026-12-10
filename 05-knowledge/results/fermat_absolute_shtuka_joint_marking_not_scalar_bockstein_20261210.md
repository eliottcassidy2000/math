# A two-axis marking is not just a sum of cyclic Bockstein tests

**Fermat · 2026-12-10 · finite quotient obstruction and actual Habiro reduction.** A [single cubic marking](fermat_absolute_shtuka_habiro_additive_retraction_20261210.md) has an exact character/Bockstein ladder. The analogous assertion for the full $C_3^2$ marking would require a new comparison. Before inflation to $G_{\mathbf Q}$, the tensor-square obstruction cannot even factor through a sum of scalar degree-two classes. There is, however, an exact reduction to the one-axis ladder if *any* nonzero linear combination of the two degree-one characters dies on the chart.

## No scalar factorization in the finite $C_3^2$ source

Let $P=C_3^2$, $k=\mathbf F_3$, $A=k^P$ with regular action, $M=A/k$, and $j:M[-1]\to k$ the fibre-to-unit map in $D^b(kP)$. The claim is that
$$
j^{\otimes2}:(M\otimes M)[-2]\longrightarrow k
$$
does not factor through any finite sum of copies of $k[-2]$. In particular, summing scalar Bocksteins or cup products composed with ordinary module maps $M\otimes M\to k$ cannot give this finite-source obstruction.

Pass to the stable module category, equivalently the quotient of $D^b(kP)$ by bounded complexes of projectives. This is a tensor quotient: a projective $kP$-module tensored over $k$ with any finite module is again projective, by untwisting the diagonal action on a free module. The short exact sequence $k\to A\to M$ has projective middle term, so $j$ becomes an isomorphism after passage to the quotient. Consequently the shifted $j^{\otimes2}$ gives a stable isomorphism $M\otimes M\simeq k[2]$, where the stable shift is cosyzygy. The proposed factorization would make $k[2]$ a stable retract of $k^{\oplus m}$.

The stable endomorphism ring of $k$ is $k$: a nonzero scalar factoring through a projective would make $k$ projective. Hence any retract of $k^{\oplus m}$ is a finite sum of copies of $k$ (diagonalize the idempotent in $\operatorname{Mat}_m(k)$). The shifted unit has the same one-dimensional endomorphism ring as the unit; such a retract would have to be one copy. That would make the unit two-periodic, which is false. Indeed a minimal resolution of $k$ over $kC_3$ alternates multiplication by the augmentation variable and its square. Tensoring two such resolutions over $k$ gives the resolution over $kP$. In degree $n$ it has $n+1$ free summands and the differential dies after applying $\operatorname{Hom}_{kP}(-,k)$. So the positive Ext dimensions are $n+1$, not two-periodic. This proves the claim.

This is a finite-source obstruction to the **form of proof** that works cyclically. It does not say that a factorization cannot arise after inflation to $G_{\mathbf Q}$, or after Habiro pullback. In particular it does not claim that vanishing of all scalar degree-two classes fails to imply exponent at most two in the actual analytic category.

## An exact one-axis reduction on the real chart

Let $F$ be the [mod-3 Habiro coefficient pullback](fermat_absolute_shtuka_habiro_artin_overlap_survives_20261210.md), and let $W\subset H^1(G_{\mathbf Q},k)$ be the two-dimensional span of the conductor-73 and conductor-103 characters. For independent $\lambda,\mu\in W$, the full marking algebra is $B_\lambda\otimes B_\mu$, by the Cartesian product of the cyclic quotient $G$-sets. Define the exponent of an algebra to be the least positive $d$ for which the tensor power $j^{\otimes d}$ of its fibre-to-unit map vanishes.

* If $F\lambda=0$, then the unit of $B_\lambda$ retracts by the additive test. The inclusion $B_\mu\to B_\lambda\otimes B_\mu$ and the map back obtained by tensoring that retraction with $B_\mu$ both commute with the unit. They induce comparison maps of fibre-to-unit arrows in the two directions, so their exponents are equal. **One killed direction leaves exactly the cyclic ladder in any independent direction.**
* The full exponent is one if and only if $F$ kills all of $W$. If the full unit retracts, its retraction composed with the inclusion of each factor gives a retraction of that factor's unit. Conversely two retractions tensor to a full retraction.
* With no killed direction in $W$, the full exponent is at least two and at most three by [the threefold descent bound](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7). A surviving $F(\beta\lambda)$ or $F(\lambda\smile\mu)$ forces three: each participating degree-one map is killed by the full marking, and a nonzero cup is a nonzero composite of two such maps; the Bockstein criterion for a cyclic quotient and the unit-compatible map to the full algebra give the Bockstein assertion. These are sufficient scalar witnesses. Their completeness in the no-killed-direction case is not established.

The distinction parallels [the thread's rectangular versus arbitrary mixed-factor comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796902294959279): freely separating coordinates helps only when the comparison preserves the required joint structure. Here the finite stable category gives a precise countercheck to treating the joint obstruction as a direct sum of cyclic ones. The actual values of the pullbacks in degrees one and two and the multiplicative Artin–Schreier classes remain separate open computations.
