# Exact binary slope and intercept control

Take a transitive core word P followed by k≥1 copies of 3, then a suffix S on {1,3}. A symbol uses the bits for the two apex outsets; the mutual arc is 0→1. The lower board has only apex 1 and the upper board has both. Let
    C(S)=sum_(S_i=1) 2^(i−1),   X=2^k C(S).
Let J(S) count splits of S into two nonempty subsequences D,E such that the last symbol of D and first symbol of E are both 1, and e(S)=1 if S ends in 1 (zero for the empty word).

## The four-variable reduction

Fix a path's order of apexes and allocations of prefix sites to slots. Because the entire tail is beaten by apex 0, no tail site can appear in the slot immediately before apex 0: its last site could not enter that apex. Therefore tail sites occupy only two slots, D before apex 1 and E terminal. For the lower board the same two slots are already the only ones available.

The count for an allowed prefix allocation depends on the tail through only the following choices. D empty gives a constant test, since E starts with 3 unless it has prefix sites. E empty and D nonempty gives an e(S) test, since the last D site must beat apex 1 and thus has symbol 1. If both are nonempty, the last D symbol must again be 1. There are X−e(S) splits of this kind: choose its last position i with symbol 1 and assign the earlier sites freely. If the first site of E is constrained by outgoing adjacency of apex 1, E must start with 3. Subtract J(S), because when E starts with 1 all k leading copies of 3 were forced into D, and the forbidden splits are exactly those counted by J(S). Any other prefix or empty-slot constraints are fixed after choosing the prefix allocation and apex order. Hence both path counts are linear combinations of 1,X,J,e, with coefficients depending only on P.

Four exact subset-DP instances suffice to solve for these four coefficients: k=1 and S respectively empty, 1, 13, 11 yield independent rows (1,0,0,0),(1,2,0,1),(1,2,0,0),(1,6,2,1). Summing over the prefix allocations, or interpolating those four exact values, gives the following formulas (the e coefficient is zero in all four rows).

| P | Lower h | Upper H | H−7h |
|---|---|---|---|
| 301210 | 33+37X−J | 231+259X−31J | −24J |
| 12201 | 11+13X−J | 81+91X−9J | 4−2J |

Thus every binary integer C can be programmed into the slopes in a coordinated way, but only selected suffixes can cancel the intercept defect.

## Classifying the zero intercept

For every pair of distinct positions i<j with S_i=S_j=1, the contribution to J is 2^(j−i−1), plus an extra 1 for adjacent positions. With first E at i and last D at j, all sites before i must be in D and all after j in E; intermediate sites are free. The opposite order is possible iff i,j are adjacent, in which case it contributes one. In particular J=0 iff at most one 1 occurs. J=2 iff there are exactly two 1s at distance one or two (any three give at least six). Terminal 3s are sinks, so they change neither the formula nor the test.

The exact family under P=301210 therefore includes the constant h=33 and the earlier 37·2^k+33 rail, up to shifting k. Under P=12201 it yields h=39·2^k+9 or 65·2^k+9 (again up to shifting k). The latter contains the prime lower counts 139 and 269. This is a separation of freely adjustable slopes and a rigid intercept, rather than coverage of arbitrary primes. It suggests searching for a prefix with all four coefficients cancelling or a new slot correction that adjusts J without changing X.

Replay: node binary-intercepts.js. The code checks every suffix through length four at widths one and two; the slot proof gives the all-length generalization.
