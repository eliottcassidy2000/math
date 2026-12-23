# Five-symbol scalar receiver: exact period-six noise cost, new balanced-deletion obstruction

Extend the [sharp four-symbol scalar correction law](hadamard-four-symbol-signed-subset-query-sharp-noise-budget-20261223.md) to five symbols. Each scalar query reads one subset sum; complements are equivalent with known total. Repeated physical reads are allowed. This is not a full marginal-table count.

**Theorem.** The minimum number m(D) of scalar reads of a five-symbol signed mass with given total, whose code has minimum scalar Hamming distance at least D, is
 - m(1)=4, m(2)=5;
 - D>=3: m(D)=ceil(5D/3)+c_(D mod6), with c_0=0,c_1=1,c_2=0,c_3=2,c_4=1,c_5=0.
Thus sizes 4,5,7,8,9,10,13,14,17,18,19,20,... . All optima can be attained using exclusively pair-subset reads (no singleton queries). Six further differences always cost ten additional reads after the first exceptional two.

This is the five-symbol version of the tetrahedral seven-cut receiver: the fractional efficiency stays 3/5 but the exact residue obstruction changes.

## 1. Essential difference tests

There are five singleton query multiplicities s_i and ten pair multiplicities w_ij for i<j. Let S=sum s, P=sum w=m−S, d_i=Σ_j w_ij. Nonzero equal-total difference vectors have coordinate sum zero. The complete distance constraints are:
1. Two-entry transfer (+a,−a): s_i+s_j+d_i+d_j−2w_ij≥D.
2. Four-entry balanced (+a,+a,−a,−a,0): if x is the zero coordinate and A,B partition the other four into two pairs, m−s_x−Σ_(i∈A,j∈B)w_ij≥D.
3. Five-entry pattern (a,a,a,−a,−2a): m minus the three pair weights between the opposite-magnitude center and its three leaves ≥D.

These suffice. With support three, no two nonzero coordinates can be opposite, and the distance dominates a two-entry transfer inside that support. With support four, opposite-pair zero queries form a union of bipartite magnitude groups, all contained in some K2,2 on the four support vertices, while the singleton zero query is the fifth symbol. With support five, zero pair queries are complete bipartite opposite-magnitude components; a K2,2 plus remaining symbol is impossible by zero-total, K2,3 and K1,4 likewise, and K1,2 plus disjoint K1,1 would leave nonzero total. Thus every zero pair set is contained in a three-edge star. This proves the sufficiency of the three patterns. All listed obstructions are integer vectors, so signed integer and real versions have the same optimum.

## 2. Finite slack geometry proves the all-order lower bound

Summing the ten transfer inequalities gives 6m−2S≥10D. Thus m≥ceil(5D/3), S≤3m−5D. Write transfer slack t_ij≥0 and t_i=Σ_j t_ij, so
 Σ t_ij=6m−2S−10D,
 2w_ij=7D−2(2m−S)+t_i+t_j−t_ij−2s_i−2s_j.
For D odd, the parity graph of t_ij must be a union of two cliques (same degree-parity groups), since t_ij≡D+t_i+t_j mod2. On five vertices this has at least four odd edges. For D even the parity graph is a complete bipartite cut with at least four edges unless empty. At m=ceil(5D/3), the odd residues D≡1,3 mod6 have total slack at most two and zero respectively, impossible.

Subtracting k copies of the uniform ten pair-query bank changes D by −6k, m by −10k and each w by −k, leaving S and the transfer slack unchanged. Crucially the four-balanced constraints are unchanged too: four pair weights cross the split, so the loss in that constraint is 10k−4k=6k. For lower-bound arguments we may even permit negative reduced w, since this only enlarges the feasible set.

It remains to exclude residue D=3 with m=6 and D=4 with m=7 in this **reduced** problem (the same exclusions then hold after every ten-read period).

D3,m6: parity forces S≤1.
- S=1 gives total slack4, exactly the odd cliques of sizes2,3. Formula for w is K5 minus the edge of the two-clique, then subtract the singleton from all its incident pair weights. Choose the zero-coordinate of a four-balanced test to be that singleton. The remaining four vertices have a cross partition of weight4 (choose the missing edge, if present, internal). Thus distance≤6−1−4=1.
- S=0 gives total slack6. If the parity graph has six edges it is K4+isolated and w is the K4, yielding a cross weight4 and distance2. If it has four edges, it is K2+K3 with two extra slack units on some edge e. The formula for w becomes the union of the endpoint stars of e minus the edge of the two-clique (allowing a negative edge is harmless). Put the endpoints of e on one side of the four-balanced test and choose two of the other three vertices for the opposite side so that the subtracted edge does not cross. Cross weight4 again gives distance2.
Both cases contradict D3.

D4,m7: S≤1. At S=0 total slack2 must be even, supported on one edge. The formula gives the union of its endpoint stars, with some four-balanced cross weight4, distance≤3. At S=1 total slack0 and w is K4 on the other vertices; choose that singleton as zero-coordinate in a balanced test, giving distance≤7−1−4=2. Thus m7 impossible. These arguments impose no nonnegativity on reduced w and hence prove the periodic lower bounds globally.

Finally D1 and D2 require m≥4 and m≥5 respectively by rank/Singleton: dimension four of the zero-total register must remain injective after puncturing D−1 reads.

## 3. Attainment

Use the pair order 01,02,03,04,12,13,14,23,24,34. Explicit optimal base banks, singleton counts all zero:
[{"D":1,"m":4,"w":[0,1,0,0,0,1,0,0,1,1]},{"D":2,"m":5,"w":[1,1,0,0,0,1,0,0,1,1]},{"D":3,"m":7,"w":[0,0,1,1,0,1,1,1,1,1]},{"D":4,"m":8,"w":[1,0,1,1,0,1,1,1,1,1]},{"D":5,"m":9,"w":[0,1,1,1,1,1,1,1,1,1]},{"D":6,"m":10,"w":[1,1,1,1,1,1,1,1,1,1]},{"D":7,"m":13,"w":[1,1,1,2,1,1,2,0,2,2]},{"D":8,"m":14,"w":[1,1,1,2,1,1,2,1,2,2]}]
The ten distinct pair cuts each read once give distance6: directly from the three constraints, the transfer and four-balanced tests each have six nonzero outcomes and the star-three test has seven. Append this package to any base bank; all distances increase by at least six. The eight bases cover every D, using D7,8 to start those residue classes beyond the low-rank exceptions.

Independent finite exhaustive slack enumeration for D=1,...,24 reproduced these counts. Given m,S, enumerate nonnegative slack t on ten edges of prescribed total and parity, enumerate five singleton counts of sum S, recover w by the displayed equation, and test nonnegativity and the fifteen four-balanced / twenty star-three constraints. The analytic parity/cross tests above close the full infinite lower bound rather than extrapolating finite data.

## Archive connections

- [Four-symbol seven-cut scalar budget](hadamard-four-symbol-signed-subset-query-sharp-noise-budget-20261223.md): 4→5 changes which sparse sign patterns carry the obstruction, though the slope 5/3 remains.
- [Full table optimal noise law on forest supports](https://github.com/eliottcassidy2000/math/commit/86ad599fd3e4a63ef9dc6c1da774fd991d79ada2), [unweighted alphabet census](hadamard-pairwise-forest-sharp-unweighted-alphabet-enumeration-20261223.md), and [mandatory-color positivity arity](hadamard-pairwise-forest-arbitrary-alphabet-root-positivity-mixture-20261223.md) distinguish actual scalar subset reads from joint projection tables.
- [Marked signed four-clock transport](hadamard-pairwise-forest-multipartite-path-distance-census-20261223.md) illustrates why pairwise forest reconstructibility does not erase an independent higher sign partition.

This is exact linear receiver mathematics, not a proof about an unrestricted computational complexity class or cryptographic claim.
