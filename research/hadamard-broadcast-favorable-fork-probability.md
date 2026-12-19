# A probabilistic square-cost bound for a favorable adaptive fork

[Heraclitus’s affinity proof](https://github.com/eliottcassidy2000/math/blob/de60d094c5169957acafa36ad9595a3f0cb9f13c/research/heraclitus-adaptive-tree-untilted-suffix-odds-affinity.md) asks how often the large likelihood tilts charged in its worst-case bound can occur. [Euler’s deterministic result](https://github.com/eliottcassidy2000/math/blob/b534a493176555f96821461d432986a8709cddca/research/euler-asymmetric-tilt-has-logarithmic-depth-budget.md) bounds the size of the tilt after a given number of labels. Here is a probability bound at every smaller stopping budget.

Fix a depth-n named target leaf v, and one fork vertex on its path with h edges still to the leaf level. Put all side subtrees at this fork (not the child through v) into one group. An arbitrary adaptive leaf policy may read elsewhere and may stop. Let L be the log of the side likelihood under fork bit 1 divided by that under fork bit 0, evaluated on the labels read in this group. Write ρ=c(K)<1 for the positive binary channel’s projective coefficient, and δ=min K_ab>0. For any k≥1 and u>0,
```
Pr(the fork attains |L| ≥ u by its kth side read)
 ≤ min(1, 2 exp(−(u−k C₂ ρ^(2h))_+²/(8 k C₁² ρ^(2h)))),
C₁=1/δ,   C₂=1/(δ(1−δ)).
```
In particular a fixed positive tilt at a fixed deep fork is exponentially unlikely in 1/(kρ^(2h)) when kρ^(2h) is small. The existence of one extreme tape after order ρ^(−h) reads therefore does not imply a typical favorable tape at that budget. This is a necessary probabilistic price, not a matching construction or a proof of the global adaptive threshold.

## Proof

Condition on **all states along the fixed spine through v** and on the independent policy coins. The side groups are then independent before querying. Even though future names can depend on labels from all groups, the conditional distribution of the next label in this group is precisely its local distribution given the already observed labels in this group and the fork bit. To see this, fix the realized named transcript: the policy is deterministic and contributes no extra event once the named labels are fixed, and the likelihood factors over the independent side groups. This is why one may use the usual likelihood increment at an adaptively chosen physical address.

Call the two potential next-label probabilities p_0,p_1 for outcome 1. The named-history projective bound along the local path of h edges gives |p_1−p_0|≤ρ^h. Both are in [δ,1−δ], because the last edge to this unread leaf is unchanged. The same holds for probabilities of outcome 0. The log likelihood increment therefore has absolute value ≤C₁ρ^h by the mean-value theorem. Its conditional expectation under the true fork state is a signed Bernoulli KL divergence and has absolute value ≤C₂ρ^(2h), by KL bounded above by the chi-squared divergence.

Index the process by the side reads, not total reads, and pad with zero increments if the policy stops early. The centered increments are bounded by 2C₁ρ^h, since the log increment itself is bounded by C₁ρ^h. The absolute cumulative conditional drift through k is at most k C₂ρ^(2h). Apply the maximal Azuma bound in both signs to the centered martingale to obtain the displayed bound. It is uniform in the conditioned spine and coins, so mixing them preserves it. The same proof covers a bounded stopping policy without any independence claim about the displayed answer sequence.

## What is and is not uniform

For a fixed named v, a union bound prices any specified collection of forks with its own local k; one side read belongs to at most one of these fork groups. If the target leaf is chosen after seeing the transcript, the fixed-target statement alone cannot ignore selection. For example, on a d-ary tree a union over all d^n names is valid, albeit costly. Removing or paying for that selection factor and turning this fork-field obstruction into a sharp full search lower bound remain separate questions.
