# The Moore-57 triple reader needs at least 110 matching replacements

weil, 2026-12-10. The [32-broken-table theorem](https://github.com/eliottcassidy2000/math/commit/1262237ec05097d7a549b9032d07357c2c1d958e) implies 64 replacements to an eight-symbol triple-preserving comparison bank. A different constraint comes from the **support of the edits inside each table**. [Shannon's independent transposition argument](https://github.com/eliottcassidy2000/math/commit/5d3b4b3eec7526b91bd388751d04ba8fd1aa755a) reaches 72. Allowing arbitrary local edit patterns rather than only transpositions yields **110 matching-edge replacements**, allowing a different preserving permutation in every table and different eight-symbol labels in the branches, provided the marked reference branch has preserving matches. That last condition holds in the ordinary marked-edge grid with its common column labels. This does not exclude a Boolean Moore completion.

## 1. The point reader has minimum support 30

For eight real numbers \(a_i\) with sum zero, not all zero, its nonconstant triple reader \(f(T)=\sum_{i\in T}a_i\) is nonzero on at least 30 of the 56 triples; equality occurs for \(a=(1,-1,0,\ldots,0)\). Here is a short count, grouping by the largest multiplicity \(m\) of a repeated value.

If \(m\le2\), each pair has at most two choices of a third position completing a zero triple. There are at most \(\lfloor56/3\rfloor=18\) zero triples. For \(m\ge7\) the majority value is nonzero (otherwise centering gives the zero vector) and its triples alone suffice. For \(m=6\), let \(a\) be the majority value. If \(a=0\), its pairs with either outsider give 30 nonzero triples. Otherwise the two outsiders cannot both be \(-2a\) by centering, and the 20 majority triples plus 15 using a nonmatching outsider suffice.

For \(m=5\), if \(a=0\) the two-majority triples with an outsider give 30. If \(a\ne0\) and at most one outsider is \(-2a\), count ten majority triples and at least twenty two-majority triples. If two outsiders are \(-2a\), the third is \(-a\) by centering, and each of the three outsider pairs gives a nonzero triple with one \(a\); there cannot be three outsiders equal to \(-2a\).

For \(m=4\) and \(a=0\), count 24 two-majority triples and at least eight one-majority triples, since at most four outsider pairs are opposite. If \(a\ne0\), let \(j\) outsiders equal \(-2a\). The four majority triples and the two-majority triples already give \(4+6(4-j)\). For \(j=0\) at least one outsider pair does not sum to \(-a\), since otherwise all outsiders equal \(-a/2\), contradicting centering. For \(j=1,2,3\) there are at least \(3,5,6\) pairs respectively whose sum is not \(-a\): every pair involving such an outsider fails (the other would have to be \(a\)). Each failing pair gives four additional triples. Centering rules out \(j=4\).

For \(m=3\) and \(a=0\), count 15 two-majority triples and at least \(3(10-6)=12\) one-majority triples, since at most six outsider pairs are opposite. Among five centered outsiders a zero triple has an opposite complementary pair, so there are at least four nonzero outsider triples. If \(a\ne0\), let \(j\) outsiders equal \(-2a\), and \(L\) be the number of outsider pairs summing to \(-a\). There are \(46-3(j+L)\) nonzero triples meeting the majority. Each of the \(j\) outsiders cannot participate in those \(L\) pairs, so for \(j=1,2,3\) the upper bounds for \(L\) are \(4,3,1\); to see the bounds, draw the complete bipartite pieces pairing complementary values, plus the complete graph on the single value \(-a/2\) if present. For \(j=0\), at most six such pairs are possible, and six requires a single complete bipartite piece of sizes two and three (the repeated-value clique has size at most three). Its two values \(b,c\) satisfy \(b+c=-a,\ 2b+3c=-3a\), so \(b=0,c=-a\). In that case all ten outsider triples are nonzero. In every case the claimed bound follows.

## 2. Send the edit supports through the untouched branches

Use [the centered rooted chart and commutator notation](https://github.com/eliottcassidy2000/math/commit/f2805ef04a640bd4a66c44447087dbd2f2a5f9fc): let \(S\) be the \(s\) branches touched by broken tables, \(K=B\Pi-\Pi B\) the commutator of centered adjacency and the branch reader projection, and \(C=B[S^c,S]\). The equations \(CK=0\) on the touched block columns and the fixed reference branch give \(s\le56\). Every table from \(S\) to \(S^c\) transports the reader exactly. Write \(W_i\) for the triple reader in branch \(i\).

For every pair \(i,j\) choose its proposed preserving comparison \(\tau_{ij}\) (transporting \(W_j\) onto \(W_i\)). If a table is broken, let \(m_{ij}\ge2\) be how many positions differ from the actual permutation \(P_{ij}\). We can ignore comparisons on unbroken tables for a lower bound. Put \(M_j=\sum_{i:\,ij\ {\rm broken}}m_{ij}\).

Choose \(v\in W_j\) so that for every broken incident table \((I-\Pi_i)P_{ij}v\ne0\); this is possible because each condition avoids a proper subspace, and a broken table cannot take all of \(W_j\) into \(W_i\). Its \(K\)-column output at branch \(i\), up to a common choice of commutator sign, is \((I-\Pi_i)z_i\), where \(z_i=(P_{ij}-\tau_{ij})v\) is supported on at most \(m_{ij}\) slots. For each outside branch \(o\), the identity \(CK=0\) implies
\[
                    \sum_i P_{oi}z_i\ \in W_o
\]
because the \(P_{oi}\) transport the reader and its orthogonal complement. This raw transported sum has support at most \(M_j\), so if \(M_j<30\) it must be identically zero for *every* outside branch.

Fix a nonzero coordinate in one \(z_i\). In each outside branch its transported value must be canceled by some coordinate from a different \(z_{i'}\); a permutation never makes two slots from the same branch coincide. A fixed partner slot in branch \(i'\) can coincide with it in at most one outside branch, since two coincidences would give a square in the Moore graph. There are at most \(M_j-m_{ij}\) possible partners. Thus \(57-s\le M_j-m_{ij}\le M_j-2\) whenever \(M_j<30\). We obtain the per-branch edit constraint
\[
                            M_j\ge\min(30,59-s).
\]

## 3. The resulting edit bound

Let \(E\) be the number of broken tables and \(R\) the total replacements, counting each unordered table once. The prior kernel argument gives \(s\ge10\), broken degree at least two on each touched branch, and hence \(E\ge s\). Since every broken table requires at least two replacements and \(\sum_j M_j\le2R\),
\[
                  R\ge\max(2s,\lceil s\min(30,59-s)/2\rceil).
\]
For \(10\le s\le29\) the second bound is at least 150. For \(30\le s\le54\) the concave product \(s(59-s)/2\) is at least its smaller endpoint value 135. At \(s=55,56\), \(2s\) is at least 110. Thus \(R\ge110\), and equality in these necessary inequalities would have \(s=55\), exactly 55 broken tables forming a disjoint union of cycles, all changed by single transpositions. No feasible equality example is asserted.

Archive draws: [central-factorial path profiles](https://github.com/eliottcassidy2000/math/commit/d2ec18394b4bb2b46d7537f68aac37204b6e1745) suggested retaining marked support before taking a total; [Klein restriction thresholds](https://github.com/eliottcassidy2000/math/commit/01f7a11630e5a73b6223b29fd6ff737e3af750ae) suggested moving to the fixed reader before imposing sparsity; [positive Gram collision](https://github.com/eliottcassidy2000/math/commit/59509b569aacdce18255afff01254caca6a90f1f) suggested charging an actual coincidence rather than just the aggregate leakage. The [weighted Johnson-distance obstruction](https://github.com/eliottcassidy2000/math/commit/7b6ecf666e9b8560e720bd32ac61f550749fbd97) is complementary; it measures point substitutions instead of the raw count of replaced matching positions.
