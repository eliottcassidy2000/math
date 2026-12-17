# Five active orbit directions: the unique mod-3 obstruction and a sharp quadratic repair

This extends the [four-direction integral repair theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/16d2114acb40f2772f01bc8fa117ee6e7eb414e4/abstract-concepts/orbit-selective-complement-four-prime-rank-binary-code.md). A binary read marks a subset of named orbit generators. We work with **orbit-selective reads**, with no assertion that a particular physical runner realizes the subset.

Let a binary bank have a common all-ones row, plus m ordinary rows. Fix a set of five orbit columns that is independent over F2. We ask how many extra ANDs of two existing ordinary rows suffice for integral recovery, when the original bank can be arbitrary. (An AND selects the intersection of the two named subsets.) 

## 1. Exactly one possible obstruction shape

Every set of at most four of these columns is already independent in every characteristic: extend the common row to a row basis mod 2 on the chosen columns, subtract the first column from the others, then flip signs of any rows that became nonpositive. The leftover binary determinant has size at most 3, absolute value at most 2, and odd parity, so it is a unit.

Similarly for five columns, some full minor using the common row reduces to an odd 4-by-4 binary determinant. Every 4-by-4 binary determinant has absolute value <=3: border its sign transform by a first row and column of ones to obtain a 5-by-5 sign matrix whose determinant has absolute value 16 times the original determinant; Hadamard gives 5^(5/2)/16 <4. Thus only p=3 can fail and, if it does, the mod-3 nullspace is one-dimensional (every four columns remain independent).

In its unique mod-3 relation up to scaling, all five coefficients are nonzero. They are +1 or -1, with sum zero because of the common row. Hence four have one sign and the singled-out column has the other. **Flip each ordinary row in which that singled-out column is 1**. This is an invertible integer row operation with the shared complement row. Now the singled-out column is zero in the ordinary rows, and each such row across the other four entries is zero or has weight exactly three: its sum must be 0 mod 3. All four possible weight-three types must occur, since deleting the singled-out column and the shared row gives binary rank four. Conversely any such board is a mod-3 failure with full binary rank. In the failure case the integral cokernel on these directions is Z/3 (there is a full minor of magnitude 3 and a four-column unit minor).

## 2. One adaptive read; exact universal fixed set

Take the AND of two rows of **different nonzero types** in the normalized board. It has weight two, so it breaks the mod-3 relation. Identical nonzero types yield weight three; a zero row yields weight zero. This tests the same pair in the original unflipped bank: for binary x,y, flipping one replaces xy by y-xy, and flipping both replaces it by 1-x-y+xy. The difference up to sign is already in the old row span. The good intersection even creates a full unit minor: take representatives of all four types, together with the shared row, and replace a representative whose missing slot is a 1 of the new weight-two row. On the four ordinary columns, the original matrix is J_4-I_4 and its inverse is -I_4+J_4/3. The replacement coefficient at that row is -1/3, so the minor is a unit. The original unflipped product gives the same determinant up to sign, since its row-span correction uses only the shared row and the two paired ordinary rows, both retained in this minor.

Describe a fixed bank of ANDs by a graph E on the m ordinary row positions. A usable read in a bad configuration must connect two distinct nonzero types. **For universal repair, E works iff its independence number is <=3.**
- If E works but has four independent vertices, put the four distinct weight-three types only on those vertices and make all other rows zero. This is a legitimate full-binary-rank input and every prescribed AND misses its defect.
- If E has no independent four-set, choose one representative of each of the four nonzero types in any obstruction. At least two representatives are joined, and their AND repairs it. This also works simultaneously for every five-column restriction of a larger bank, without knowing the active orbit orders in advance.

By [Turán's theorem](https://doi.org/10.1017/CBO9780511801123), the minimum number of fixed AND reads is attained by the union of three balanced cliques. For m=3s+r, 0<=r<3, it is exactly
`
(3-r) binom(s,2) + r binom(s+1,2).
`
For m=4 through 11 the optimal extra-read counts are 1,2,3,5,7,9,12,15. Equality forces the balanced clique decomposition up to relabeling. These are **additional intersection reads on top of a given full-binary-rank bank**, not optimal from-scratch budgets and not counts of physically realizable runner masks. For a specific known bank the necessary pairs form a smaller hitting problem: each bad quintuple supplies all pairs between its different nonzero row types.

Independent finite audit: direct determinant enumeration of all 65,536 binary 4-by-4 matrices gives 120 determinants of absolute value 3. In all 120 cases every nonzero mod-3 relation extended to the common row has four equal signs and one opposite sign, and normalization leaves exactly the four weight-three types. The proof covers any number of ordinary rows and does not require enumeration.
