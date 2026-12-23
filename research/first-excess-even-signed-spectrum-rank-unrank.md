# Direct signed rank and unrank for the full even three-gap bank

Use the [signed lexicographic theorem](https://github.com/eliottcassidy2000/math/commit/b59e011ee87c1f43c656be230d316c8a6def6919) for radix b>=4 and even width r>=6. This is within the three-defect stratum; it does not assume a signed comparison with other strata or extend the ternary theorem.

Set N=r−3 and A=floor(N/3). For ordinary-sorted gaps i<=j<=k with sum N, the row with first gap i contains j from i to B_i=floor((N−i)/2), with k determined. Each row therefore has weight w(i)=B_i−i+1. The proved order sends the odd i rows first in increasing order, then even i rows in decreasing order. Within a row it sends odd j first in increasing order, then even j in decreasing order.

Here are constant-time prefix counts for the rows. Write i=2t+p with p=0,1. With H_p=floor((N−p)/2)+1−p,
   
    w(2t+p)=H_p−3t,
    S_p(u)=u H_p−3u(u−1)/2.

S_p(u) counts the first u rows of parity p in *increasing* order, even though the actual even order is decreasing. Let U_p=max(0,1+floor((A−p)/2)). The number of preceding rows' entries is S_1(t) for odd i, and S_1(U_1)+S_0(U_0)−S_0(t+1) for even i. Within the row, for odd j count the odd integers in [i,j−1]; for even j count all odd integers in [i,B_i] plus the even integers in [j+1,B_i]. Add the two counts to obtain rank zero at the top.

For unranking, compare the rank with S_1(U_1); this selects the parity. In the odd block binary-search its increasing prefix S_1; in the even block binary-search the reversed prefix S_0(U_0)−S_0(U_0−u). This recovers i, then the position within the row selects j by stride two from the appropriate end. Thus rank takes O(1) arithmetic operations, and unrank takes O(log r) comparisons, with no eigenvalue evaluation. The total number of distinct values is floor((N²+6N+12)/12), the standard count of partitions into at most three parts (or sum both S_p(U_p)). As in the [all-odd indexing](https://github.com/eliottcassidy2000/math/commit/4a5252465bfcd44902ce47a90cb441a0295b002b), the actual residue multiplicities are 4r, 2r or 2r/3 for zero, one or three equal pairs; zero gaps do not change the circular-order count.

The [signed transfer](https://github.com/eliottcassidy2000/math/commit/72c7e53e4353ebb9cda86997026f1672f127a101) gives parity to the address, the [single-mark position read](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) distinguishes named placements from rotations, and the [binary one-hole identity](https://github.com/eliottcassidy2000/math/commit/3b9f1d558ade85dec5e18fdc13547d74503de0fe) distinguishes an index of values from an index of residues.
