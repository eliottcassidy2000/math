# Multi-direction erasures in a punctured Gilbreath parity bank

Start with the [arbitrary-depth three-branch recurrence](https://github.com/eliottcassidy2000/math/commit/b21565a6cd28d077a618945198da878f3d83a2b8) and the [dyadic response spectrum](https://github.com/eliottcassidy2000/abstract-structures/commit/4a1fe3e44d3c8134414a5d259607adf5fc736547). For a code C let d_k(C) denote the smallest number of erased coordinates that can hide k independent source changes: equivalently, the smallest union of supports of a k-dimensional subspace. Write d_0=0, and d_k=+infinity above the dimension. This is source parity only, not the integer comparison signs or the orange roof.

Write d=B+r with B a power of two, 0<r<B. The code is (F,L,F|_r+L). For a subcode of dimension k, project onto U in the F branch, and let K be its kernel as a subspace of the L branch. Then dim U+dim K=k. The exact formula is
```
d_k(C_d) = min [ |supp U| + 2 |supp K| + |supp(U|_r) minus supp K| ],
```
where the last term denotes the cardinality of the set difference, and the minimum is over U<=C_B, K<=C_r of combined dimension k. To see this, at a position covered by K both small branches necessarily move. Outside that support, if U restricted to the position moves, then at least one of the small branches moves. All lower bounds are met simultaneously by the split subcode (F,L) in U × K. Thus coupling the coordinates does not improve the optimum over a split subcode, but the support-overlap term must be retained. In particular if 2 d_k(C_r)<B then d_k(C_d)=2 d_k(C_r): any nonzero full projection costs at least B by itself.

## One step after a dyadic cut

For d=B+1, B>=2, write N=3^log_2(B), the length of the full dyadic bank. The single retained lower cell has index j. For all k<B,
```
d_k(C_(B+1)) = min( d_k(C_B), 2+d_(k-1)(C_B) ).
```
Indeed, a k-dimensional dyadic subcode minimizing support can be taken to vanish at j: since k<=B−1 an eval-kernel gives a code of that dimension missing some coordinate, every minimizer has at least one missing coordinate, and transitivity of the independent ternary-axis permutations moves its missing coordinate to j. The other case has K=C_1 and deliberately pays for both small coordinates. At k=B the answer is N+1: the projection with K=0 uses all N coordinates plus at least one added cell, while d_(B-1)(C_B)=N−1 because distinct nonzero tensor columns are independent in pairs over F2. The answer at k=B+1 is N+2.

For example, one erasure direction costs just 2 at every B+1, but two directions cost B+2 for B>=2 (use the dyadic distance and d_2(C_B)=3B/2 for B>=4, derived from a zero slice or at least three nonzero slices). At depth 13, one direction costs 4, but two cost 12: write 13=8+5; projection dimensions 0,1,2 cost at least 2 d_2(C_5)=12, 8+2d_1(C_5)=12, d_2(C_8)=12 respectively, and dimension zero attains the bound. The Pareto distinction is between losing a single recursive address and erasing a genuine plane of addresses.
