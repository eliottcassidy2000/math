# All optimal noisy modular path banks are boxed plane partitions

Euler's fixed-bank noisy modular path theorem (seminar 1798037244.589219) gives minimum D(2+floor((n−2)/(q−1))) for odd q>=3 and target projective Hamming distance D (for e errors and f erasures use D=2e+f+1). Here is the complete optimum census and its weighted-cost extension. The interval repair is literally a Ferrers plane partition.

Put l=q−1, M=n−2=kl+r (0<=r<l). Every optimal unweighted bank reads each endpoint exactly D times and uses kD total interior multiplicity. The remaining necessary and sufficient constraints from Euler are that every contiguous l-window in the M interior positions has total mass>=D. Endpoints supply the unequal-offset guard; for a pair of ports separated by a multiple of q, the first l strictly interior sites already give D disagreements with the common endpoint value. Other offsets disagree at both endpoints. Thus no hidden larger-distance condition remains. We count banks as multiplicity vectors, not read order.

## Exact optimum characterization

If k=0, no interior reads occur and the optimum is unique. Otherwise partition the first kl interior positions into consecutive blocks of length l, followed by tail of length r. Every block has mass exactly D, tail0, because their total is kD. Within block i put prefix c_i(s) equal to mass in positions 1,...,s, 0<=s<=l. For a window starting s sites after the beginning of block i and crossing into block i+1 its total is D−c_i(s)+c_(i+1)(s), so the sliding window constraints are exactly
 c_i(s)<=c_(i+1)(s) (all consecutive blocks, 0<=s<=l).
At the last block, crossing into the final r zero sites imposes c_k(s)=0 for 0<=s<=r. By the monotone prefix relations, all blocks have zero in their first r positions. Conversely these constraints imply every l-window condition. Therefore each block uses only l−r sites and the prefix arrays are weakly ordered across blocks.

Write a_(i,1)<=...<=a_(i,D) for the sorted locations of its D copies after removing the r forced zero sites (each in {1,...,l−r}). The prefix inequalities are exactly a_(i,j)>=a_(i+1,j) for all j. Reverse the block order and shift entries by1. The resulting array, with k rows and D columns, is a weakly monotone array of heights 0,...,l−r−1, i.e. a boxed plane partition after reversing one or both axes. This correspondence is bijective.

Hence the number of ALL optimal banks is the MacMahon box product

 product_{i=1..k} product_{j=1..D} (i+j+l−r−2)/(i+j−1).

For completeness this follows by adding the row index to the weakly increasing height array, yielding semistandard tableaux of rectangle (D^k) with entries <=k+l−r−1. The hook-content formula is prod_{i=1}^k prod_{j=1}^D (k+l−r−1+j−i)/(D−j+k−i+1), which after reversing row and column in the denominator and reindexing i yields exactly the displayed ratio product. For D=1 the count is the multiset binomial binom(k+l−r−1,k); if r=l−1 each block has only its last site allowed and the optimum is unique. For q=3,r=0 the optimum count reduces to binom(k+D,k), a two-dimensional Ferrers boundary.

## Weighted read costs: exact D-fold decomposition

Now give each site arbitrary positive cost. Fix the D endpoint copies (extra copies never help an interval constraint). Every feasible interior multiset meeting each l-window at least D times decomposes into D single-window hitting banks: sort its copies by location (ties contiguous) and cyclically label them 1,...,D. Every l-window contains a contiguous subsequence of this list with >=D copies, hence sees every label. Each color layer is a valid single-cover bank. Conversely D copies of any one-cover bank suffice.

Therefore the optimal weighted cost is EXACTLY D times the minimum weighted one-cover cost plus D times the two endpoint costs. No integer-programming gap arises even when weights are large and nonuniform. The one-cover problem is a shortest path on the ordered interior sites with sentinel points 0 and M+1: the gap between consecutive selected points must be <=l (else at least l unselected consecutive sites), and traversing a selected interior site pays its given cost; endpoint sentinels have zero additional cost here because their copies were priced separately. The direct DP is O(M l), or a moving range-minimum structure reduces it further. This produces a literal weighted repair and explains why repeating the best noiseless bank costs exactly a factor D in this path model (not in arbitrary receiver geometries).

## Replay

For q=3,5,7,9, M=0..10 and D=1,2, directly enumerate every nonnegative interior vector of mass kD and test all sliding l-windows. 88 parameter cases, 118,380 multiplicity vectors, zero discrepancies against the plane-partition product. Example M=10,D=2 gives optimum counts 21,6,3,21 respectively at q=3,5,7,9. The different forced remainder r changes the box height, not just total mass.

## Archive roads

- [Guarded ternary allocation and Ferrers carry atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): leftover sites r are forced zeros, the remaining positions are a weakly ordered address, and the entire plane partition keeps all mixed prefix information.
- [Dyadic slack path packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/dyadic-slack-path-packing.md): exact saturation on disjoint windows gives the rigid mass D per block; shifted windows enforce the complete interblock gluing.
- [Fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger): the optimum count is not the number of physical read orderings. Sorting and cyclically assigning read copies supplies an independently marked layer decomposition, which gives the weighted optimum without extra information.

This is a fixed-bank fault-distance theorem for the known modular path and free common phase offset, not an assertion about arbitrary joint queries or open number-theoretic conjectures.
