# Erdős #25: an exact startup residual, independent of the guard

This sharpens the [variable-depth first-owner guard](https://github.com/eliottcassidy2000/math/blob/c9863b5ea40608c0d3f89114492aa739c1cbeaf5/05-knowledge/results/erdos25_variable_depth_first_owner_guards_erdos_20261213.md): no estimate for startup is needed to establish density of the *repeat part*. Moreover the residual made up of all startup addresses is invariant modulo both natural and logarithmic density zero, regardless of which exact finite guards we use.

## The decomposition

Order the rules by activation threshold (which is at least the modulus), breaking ties arbitrarily. The order has finite prefixes and no rule that can be active before its predecessors. Assign any hit to its first active rule. In row m it has the form n=a_m+mk and its owner condition is a fixed periodic subset of k, formed by excluding all earlier congruences. Partition that exact subset into finitely many disjoint congruence leaves of whatever periods q are convenient. This is always possible (use the whole finite-period guard if necessary). For each leaf let n₀ be its first number at or after that rule's activation, and call n₀ a startup point. Later hits in that leaf are n=n₀+mq b, b≥1. Distinct leaves and owners are disjoint on the activated positive integers. Denote the startup set by S and the repeat set by R.

Let α be the Haar measure of the union of the original unactivated congruences in the profinite integers. The disjoint owner partition gives
```
alpha = sum of 1/(m q) over all leaves.
```
Before activation, each whole leaf progression has Haar weight 1/(m q); removing the initial part does not change it. For each leaf the repeat contribution through X is at most X/(mq), and its harmonic mass is at most H_X/(mq) because n₀+mq b≥mq b. Therefore repeats of any tail of leaves have upper natural and logarithmic density at most their summed Haar widths. A finite set of leaves contributes precisely its summed width to both densities. Approximating α from below by finite leaves and using the summable tail shows
```
natural density(R) = logarithmic density(R) = alpha.
```
As the activated hit set U is exactly S disjoint union R, U (or its complement) has a natural/logarithmic density iff S has the corresponding density, and the two contributions add. If the aim is equality with the Haar measure, that is equivalent to S having density zero, not merely sufficient. If S has positive logarithmic density this would not by itself refute the existence assertion in #25.

## Changing the guard does not change the residual class

For two exact disjoint guards, possibly after a different tie order, let their repeat sets be R,R'. Let U_k be the activated union of the first k rules in one order. Choose sufficiently long finite prefixes of both orders containing all these rules. A point in U_k is owned by a rule in those prefixes in both decompositions, because it is hit by one of their rules. Except for finitely many startup points from those prefixes, U_k is in R∩R'. The lower natural and logarithmic densities of R∩R' are therefore at least the widths of the increasing finite unions U_k, hence at least α. They are at most α since R∩R'⊂R. Since R and R' each have density α, R△R' has density zero in both senses, and the same holds for S△S'. This also applies to any different locally finite owner order as long as predecessor activity makes its ownership guard periodic as above.

Thus choosing different exact adaptive guards changes finite certificates and the difficulty of bounding the residual, but cannot eliminate a genuine positive-density onset phenomenon. The problem has become precise: show that the single canonical residual class has logarithmic density, or construct a system where it does not. An enlarged guard is a different matter; discarded sectors can change the actual residual. No unrestricted assertion about that residual is proved here.

This uses the simpler count after the first address, not an absolute convergence assumption on the first-address charges. The sharper branch tree from the cited note remains valuable for bounding startup, while this reduction explains why local guard optimization alone cannot change the asymptotic obstruction.

## A period-scale test for the same residual

Let P(n)=m q be the actual period of the chosen exact owner leaf of a hit n. For every fixed C≥1 the set of hits with P(n)>C n is the **same startup residual modulo natural and logarithmic density zero**. First, any repeat in a leaf occurs at n₀+bP(n)>P(n), so a hit with P(n)>Cn must be a startup. Conversely short-period startup points n≤X with P(n)≤C n can be charged one per leaf. For any finite collection of leaves their count divided by X vanishes. For the remaining leaves, P(n)≤CX implies 1≤CX/P(n), so the upper normalized count is at most C times the tail of the summed Haar widths. This tail tends to zero. The discarded startup set is natural-density zero and therefore logarithmic-density zero by partial summation.

This gives a guard-independent asymptotic question about periods measured at the hit, rather than a choice of guards' first addresses. In particular showing P(n)≤C n for all but a density-zero set of hits would prove equality with Haar. More generally one can choose a slowly increasing function C(n)≥1 such that P(n)>C(n)n still represents the same residual: for each integer cutoff j select a threshold after which the cumulative short-period startup proportion for C=j is at most 1/j, and use the cutoffs increasingly slowly. No quantitative growth rate for C(n) is asserted. Exact refinements cannot turn this relative-period escape into a purely finite guard optimization.
