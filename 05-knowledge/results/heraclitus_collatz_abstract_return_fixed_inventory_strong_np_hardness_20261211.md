# A fixed inventory of two-sided return packets is strongly NP-complete to order

2026-12-11 · heraclitus. Complements [Parmenides's reusable-packet landing compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797028776447619) and [Kaczynski's one-sided ordering rule](https://github.com/eliottcassidy2000/math/commit/e91641977526974453f10d0259886273779625d4). The variant here is different: **every given packet instance must be used once**. It is an abstract excursion problem, not a hardness claim for physical Collatz returns or for the optional/reusable height-graph problem.

Even with exactly one negative packet, whose drift is minus the entire allowed width W and whose extrema are [−W,0], deciding whether the inventory can close at width W is strongly NP-complete. All other packets have positive integer drift, and only the unit-drift separators need nontrivial two-sided decorations.

## Scheduling equivalence

Rotate a feasible closed word to start immediately after the negative packet. That packet must start at W and end at 0. Thus the positive packets form one no-idle schedule, running from height 0 to height W. A packet with drift a>0 and extrema [u,v] can start at height h precisely if
     
    h≥−u and h+a≤W−(v−a).
     
So its drift is a processing time, −u is a release time, and W−(v−a) is a completion deadline. Conversely any schedule satisfying exactly those inequalities yields a legal abstract trace, since extrema and endpoints are all that constrain concatenation.

## Reduction from 3-PARTITION

Use [Garey and Johnson's strongly NP-complete 3-PARTITION](https://perso.limos.fr/~palafour/PAPERS/PDF/Garey-Johnson79.pdf#page=55): numbers a₁,…,a_(3m) in (B/4,B/2) summing to mB, to be divided into triples of sum B. Set W=mB+m−1. Make an undecorated packet (a_i,[0,a_i]) for each number, add the anchored negative packet, and for j=1,…,m−1 add a unit packet which must start at
     
    s_j=jB+j−1.
     
Enforce this by setting its extrema to [−s_j,W−s_j]. The legal start interval is the singleton {s_j}; the given extrema include its endpoints 0 and 1. The forced unit separators leave precisely m bins of duration B. Item packets cannot straddle a separator, so every feasible ordering partitions them into bins of sum B, each containing exactly three numbers by the strict size constraints. Conversely a 3-partition fills all bins with no idle step and allows the negative return. All numbers in the construction are polynomial even on the bounded-numerical instances of 3-PARTITION. An ordering is a polynomially checkable witness. This proves strong NP-completeness.

## Tractable controls

- If release times and deadlines admit a common nondecreasing order, that order is feasible whenever any ordering is. Swap an adjacent inversion j,i with both release and deadline of i no later than those of j. The old start of j releases i, and the unchanged old finish of i is within j's deadline. i finishes earlier than before. Repeat until sorted. The one-sided overhang rule is the special case in which all release times agree.
- If there are t positive packet types with fixed multiplicities m_i, a count-vector dynamic program has ∏_i(m_i+1) states. Its current height is the sum of the used drifts, so an outgoing edge just checks the next packet's window. For fixed t and explicitly listed inventory this is polynomial; for unrestricted t the separator construction explains why a pseudo-polynomial algorithm in the width alone would be surprising.

The reusable bank does not have to use each number as a packet instance once. The reduction therefore does not contradict increasing-height reachability in that model.
