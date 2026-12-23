# Mean tournament ambiguity is dominated by the identical-chart atom

Ordered session 199/223 · directory 000158-range-avoidance-ma-oracle (manifest-only scope). Independent continuation of 157, connecting the conditional Haar Smith condensation and fair-bit conflict warnings.

Let n=bk, t charts with first fixed and t−1 independently uniform balanced partitions, b,t≥2 fixed. There are N=(bk)!/((b!)^k k!) unordered balanced partitions. If c joined components, the labelled tournament fibre cardinality is F=2^binom(c,2). Although for (b−1)(t−1)>1 the fibre is 1 with probability tending to one, its arithmetic mean is
E F = (1+o(1)) 2^binom(k,2) / N^(t−1).
This tends to infinity superexponentially in k. The entire leading mean arises from the atom in which every chart is identical to the first partition.

Proof. Each component contains a whole number of first-chart blocks. Put d=k−c. The union of non-singleton components has at most 2d first blocks: a component of s≥2 blocks spends s−1 in d and s≤2(s−1). Every further partition outside that affected site set agrees with the first. Thus the count of ordered further-chart tuples at deficit d is bounded by
Σ_{s≤min(2d,k)} binom(k,s) [(bs)!]^(t−1).
For d≥1 this has logarithm O_{b,t}(d log k), using bs≤2bd and binom(k,s)≤k^s. The ratio of their total fibre weight to the identical tuple's weight is at most
exp(O(d log k)) · 2^(−d(2k−d−1)/2)
≤ exp(−Ω(d k))
uniformly for all sufficiently large k and 1≤d≤k−1. Summing the geometric upper bound is o(1). The denominator N^(t−1) cancels when comparing contributions; the atom itself is exact.

For the exceptional two-pairing case, log₂ F=binom(c,2) has a contrasting typical scale. From P_k(z)/P_k(1)=∏_{i=0}^{k−1}[(2i+z)/(2i+1)], c has the law of a sum of independent Bernoulli variables with probabilities 1/(2i+1). Hence
E log₂ F = ((Σ p_i)^2−Σ p_i²)/2 = (1/8)(log k)^2+O(log k).
Thus even when a mean log-fibre grows only quadratically in log k, the raw mean is controlled by a vanishingly rare total collision of the charts. These are distinct notions of uncertainty, just like Haar mass condensation vs deterministic doubled Smith replication and the fair-bit majority/conflict estimates in Gilbreath. This also quantifies why a common CRT seam and a tournament tiling should not be averaged independently.