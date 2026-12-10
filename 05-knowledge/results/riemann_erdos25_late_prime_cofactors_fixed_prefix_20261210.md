# Late prime cofactors allow an Erdős #25 CRT period of size X^(1−ε)

The [prime-by-prime CRT cutoff](riemann_erdos25_coordinatewise_core_cutoff_20261210.md) enlarges the growing-core theorem, but still deletes all late moduli at negligible reciprocal cost. That last step is unnecessary: the late **prime** cofactors can have positive reciprocal mass, yet bounded *conditional* load. They can be counted only against a fixed finite prefix, whose period costs nothing asymptotically. Under the same bounded outside gcd-load hypothesis, this proves density for arbitrary moving cores of size

    limsup_X |S_X| log(|S_X|+2) / log X < 1.                 (1)

In particular any c<1 is allowed in |S_X|≤c log X/log log X, rather than only a little-oh bound. This is a restricted theorem, not a solution of unrestricted Erdős #25.

## Assumptions and choice of scales

Use the activated distinct-moduli convention and let U be the unactivated profinite union. For n_i≤X split n_i=d_i m_i into its full chosen core part and coprime outside part. Assume the uniform forward log-gcd load M on the active outside cofactors in the key order (m_i,n_i), and that every prime used by a fixed rule eventually enters the core.

More generally, suppose |S_X| is polylogarithmic in X and a digit cap Q_X preserves the period of every fixed prefix eventually, has log Q_X≤(1−ε)log X for fixed ε>0, and discards reciprocal mass o(1) among active rules with d_i∤Q_X. This suffices. Under (1), take exactly the coordinate caps in the preceding note: they have negligible reciprocal loss and log Q_X≤|S_X|[log(|S_X|+1)+O(log log log X)], giving the asserted ε.

We also drop d_i>X^(ε/4) at negligible reciprocal cost. This is just a size guard, no longer what determines the period. To check it, put k=|S_X| and η=1/[2+log(k+2)]. The Rankin product over the core at exponent 1−η is exp(O(log(k+2))), since the j-th prime is at least j+1, (j+1)^η is bounded on j≤k, and the factors stay uniformly away from singularity. The reciprocal smooth tail above X^(ε/4) is therefore ≤ exp(−η ε log X/4+O(log(k+2))). Multiply by the O_M(1+log log X) outside reciprocal budget per d from the [cofactor amortization proof](gauss_erdos25_growing_core_amortized_cofactor_budget_20261210.md). This tends to zero when k is polylogarithmic. Both deletions remove o(X) activated hits.

Now mark the remaining rules *early* if n_i≤X^(ε/2) and *late* otherwise. Every late rule has m_i≥Y=X^(ε/4). The early rules can afford the entire growing CRT board: summing Q_X discrepancy over at most X^(ε/2) rules costs O(X^(1−ε/2)).

## Why late mass does not need a growing period

The late family has two different bounds.

* Its **number of rules** is o(X). Prime cofactors p have bounded multiplicity (charge the earliest rule with that same outside prime), so contribute O_M(X/log X). Composite cofactors in a dyadic interval (Z,2Z] contribute O_M(√Z log(2Z)), using the smallest prime divisor and its forward load bound. Summing these counts up to X gives O_M(√X log X).
* Its **maximum conditional mean on any core address** is bounded. Composite cofactors m_i≥Y have total reciprocal outside mass O_M((1+log Y)/√Y)=o(1), using the same dyadic estimates but summing with weight 1/Z. For prime cofactors Y≤p≤X, bounded multiplicity and the prime upper bound on dyadic intervals give reciprocal mass O_(M,ε)(1), not necessarily o(1). Conditional on any core address, a late rule's mean is at most 1/m_i, so a common upper bound B_(M,ε) follows.

Fix a finite prefix U_J of the profinite union, period Q_J. Count late integer hits outside U_J by summing individual rules on that complement. For each rule the discrepancy of this count from X times its unactivated Haar mass on the complement is **at most Q_J on the upper side**, by splitting into residue classes modulo Q_J and then applying integer progression counting; activation only reduces the count. The total discrepancy is o(X) because Q_J is fixed and the late family contains o(X) rules. There is no need to know the late load on individual integer residues modulo Q_X.

Under Haar, condition on the core coordinates of Q_X, which already contain the prefix period. The conditional variance of the late hit count is ≤C_M times its mean λ_late, by the usual ordered gcd inequality. Cauchy–Schwarz and λ_late≤B_(M,ε) give, on addresses outside U_J,

    λ_late ≤ (B_(M,ε)+C_M) Pr(U∖U_J | core address).

Integrate. The entire late contribution off the fixed prefix has upper normalized count at most (B_(M,ε)+C_M)μ(U∖U_J)+o(1). The late stage is controlled by the prefix **even when its global reciprocal mass is not small**.

## Put the two comparisons together

For early rules let V_X be their conditional high-load region λ_early>H on the full CRT board. The early variance argument gives μ(V_X∖U)≤C_M/H. Count U_J∪V_X periodically at O(Q_X) discrepancy. On its complement count the early individual rules by the available full-CRT budget; the conditional mean is ≤(H+C_M)Pr(U∖U_J | core address). The late contribution outside U_J is already bounded using only Q_J, regardless of V_X. Including the deletions yields

    upper density ≤ μ(U)+C_M/H
                 +(H+B_(M,ε)+2C_M) μ(U∖U_J).

Send J to infinity at fixed H, then H to infinity. Finite prefixes give the reverse inequality. No limiting monotonicity of conditional core loads is needed.

This separation answers the carrier issue in the fixed-power window: sparse late cofactors are not paid for one by one, and it is enough that their bounded mean can be compared to the uncovered part of any fixed prefix. A period as large as X or a shrinking exponent ε_X→0 is not covered: the late mean constant or the allowed prefix then needs quantitative control. The same separation of a moving fine chart from a fixed coarse test is useful in [the marked three-way prime calibration](riemann_pollock_rare_quarter_moore_circuits_and_three_way_calibration_20261210.md), but here the proof is a conditional second-moment argument, not a residue-law analogy.
