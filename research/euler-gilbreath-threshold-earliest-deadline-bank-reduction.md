# Earliest-deadline Gilbreath banks: the spare cost is one overlap number

The [all-address deadline theorem](https://github.com/eliottcassidy2000/math/blob/fc3f539fcd8ea8e7a970422b7ee0a6bfcc1ee6dd/research/gilbreath-threshold-disjoint-pair-deadlines.md) proves that by deadline D≤1152 the best distance is max(0,D−44). It leaves the minimum number of physical reads at that deadline beyond the first hole. This reduces exactly to a single scalar overlap statistic, without a subset search.

For 45≤D≤1152 and a bad complete tape x, let L_D(x) count the cuts 45 through D at which x agrees with the true upper-threshold bit. Let R_D=max_bad L_D(x). Then the exact fewest distinct cuts for achieving the full distance D−44 is

    (D−44) + R_D.

An optimal bank reads every cut 45,…,D and the R_D strongest early cuts, namely 45−R_D,…,44. The range is empty if R_D=0. Thus testing how many late exceptions one bad tape can pass, rather than selecting early/late pairs, is the only remaining finite calculation.

Proof. A bad complete tape passing cut 44 also passes every earlier cut: passing any early cut means matching the whole prefix through that cut, since the measured half-gaps are already their least positive representatives, so threshold agreement sets are nested. The cut-44 witness must fail every cut from 45 through D, because the full bank already attains distance D−44 and it passes the first 44. Consequently any bank attaining that distance must include every late cut.

For any bad x write E(x) for the number of early cuts at which it fails. These failed early addresses form a final segment of the first 44, by nesting. Its distance on the full bank is D−44−L_D(x)+E(x), so the established full-bank guarantee implies E(x)≥L_D(x) for every bad x. Retaining the r strongest early cuts replaces E(x) by min(r,E(x)). This is pointwise best among all ways to buy r early cuts. It preserves distance D−44 exactly when r≥L_D(x) for every bad x, proving the formula. In particular at D=204, R_D=1 and 161 reads are exact, agreeing with the paired proof. In larger deadlines only the known individually inconclusive late cuts can contribute to R_D, so the needed scan can ignore all other late comparisons.

This applies to the same finite five-row, cap-36 observer with true upper thresholds, and it does not claim a numerical value for every R_D or a result about infinite prime gaps.