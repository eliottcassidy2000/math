# Exact maximum survival in the Gilbreath binary lane

The [zero-run lemma](https://github.com/eliottcassidy2000/math/blob/1dcc86b7eb4cff65e54df4bccc97499805e151b3/research/gilbreath-binary-lane-maximum-survival-zero-run.md) gives a necessary condition for height M≥2 at site j after T double steps: all T initial gate bits b(0,j+1),...,b(0,j+T) must vanish. It is possible to finish the characterization. Assume all initial odd-lane entries in the cone lie in [0,M]. Then h(T,j)=M **if and only if**:

1. Those T gate bits vanish.
2. Every one of the T+1 odd-lane entries h(0,j),...,h(0,j+T) is either 0 or M.
3. The XOR of their normalized bits h(0,j+r)/M over the positions with odd binomial coefficient binom(T,r) is 1.

Notably, extremality forces the entire odd base interval to be binary at scale M, not just the odd sites in the Pascal parity support.

## Proof

The zero-run lemma supplies condition 1 and therefore all gates throughout the odd cone are zero. With such gates the odd recurrence is just ordinary absolute difference. Consider that ordinary recurrence on T+1 numbers in [0,M]. We show by induction on T that an apex M forces every entry to be in {0,M}. At depth zero this is immediate. Otherwise, the two parent apex values must be 0 and M. The subinterval producing M consists entirely of extrema by induction and leaves at most one unknown input at the opposite endpoint of the entire base.

Along the boundary of the other parent's cone there is only one varying entry in each row; every sibling on that boundary depends only on known extrema and is itself 0 or M. Consequently the value along that boundary is obtained from the unknown endpoint x by repeated applications of x↦|x−0|=x or x↦|x−M|=M−x in [0,M]. The other parent being zero therefore forces x to be 0 or M. This closes the induction even when the zero parent has nontrivial internal cancellations. On extrema alone, absolute difference divided by M is XOR; the parity recurrence yields condition 3 and proves sufficiency.

For independent fair gate bits and independent odd inputs uniform on {0,...,M}, exact survival at a specified site has probability 2^(−T−1)·(2/(M+1))^(T+1). Indeed the T gates must be zero, then all odd inputs must be extrema, and the surviving XOR is balanced (the endpoint coefficient is 1). This probabilistic example is for the stated synthetic inputs; it is not an estimate for prime-derived lanes or a proof of the prime-2 wall.
