# One marked site gate recovers both ordered hidden weight tapes

Continue [Gauss's activity-jet read](https://github.com/eliottcassidy2000/math/blob/97515b351557658eb505969130dba85fed8e9cea/05-knowledge/results/gauss_zeckendorf_wrap_activity_jet_exact_hidden_gaps_20261212.md). In the hard-core/Zeckendorf model on a cycle, keep two nonadjacent marked sites A,B. Between them there are two oriented hidden lists, read outward from A. Give their unknown positive weights a_i t and b_i t respectively. A single marked gate that scales the first hidden weight on one named side suffices to recover *both ordered lists*, not just their lengths, from two endpoint experiments. No assumption that the weights are equal is needed.

For a path with positive activities a_i t, let Z_i(t) be the partition polynomial from site i to the end, with empty tail polynomial 1. Its directed endpoint ratio R_i=Z_i/Z_(i+1) obeys
R_i=1+a_i t/R_(i+1).
Consequently R_i'(0)=a_i, and R_(i+1)=a_i t/(R_i−1). This decodes the weights in order and stops exactly when the next ratio is 1. A nonempty positive path cannot produce ratio 1. More precisely, the t^j coefficient is first affected by a_j, with dependence (-1)^(j−1) times a_1⋯a_(j−1) times a_j; this follows by propagating the first difference through the j−1 reciprocal maps. Hence for a path of maximum length L the first L coefficients determine it, and no shorter ordinary Taylor record always does (change the last weight).

In the cycle hold B unoccupied and take the calibrated ratio of the A=0 partition to the A=1 partition, removing the known activity of A in the latter. Since A=1 excludes the first site on each side, the ratio is R_left R_right. Scale only the first hidden activity on the left by z. Then
R(t,z)=R_right(t)·(1+z a_1 t/R_left,tail(t)).
Two distinct z reads (for instance 0 and 1, or 1 and 2) recover its intercept and slope exactly. The intercept is R_right. The slope divided by the intercept is a_1 t/R_left,tail; its leading coefficient recovers a_1 and series division recovers the left tail ratio. Apply the directed decoder to both. Formally, enough coefficients through degree max(left length,right length) suffice for reconstruction, taking the finite list length bound as known.

Without the gate, the same calibrated ratio is invariant under exchanging the two hidden lists. With the gate, even one endpoint contrast separates their full order. This complements the small-t distance test rather than requiring a distinct activity variable at every hidden site.
