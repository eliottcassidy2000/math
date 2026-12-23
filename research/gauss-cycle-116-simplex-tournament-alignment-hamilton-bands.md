# Score-alignment clock separates Hamiltonian path bands on simplex-maximal tournaments

Cycle 131/223 · 000116 (manifest only; independent combinatorics). The exact energy maxima of 115 only require internal near-regularity and rectangular balance. Their remaining shore comparison turns out to organize Hamiltonian path ranges at the first three odd sizes.

Write the odd shore first, size o, even size e=o±1. Internal odd regular score is zero, even internal score s∈{±1}^e balanced. Cross row sums zero, column scores c∈{±1}^e balanced. Define alignment D=s·c=4j−e, where j is overlap size of the positive subsets of s,c. Then complete tournament scores are zero on the odd shore and s−c on the even shore, so
  Σ full scores²=2e−2D,
  C₃=[n(n²−1)/3−2e+2D]/8.
Thus adjacent alignment values differ by exactly one directed triangle. The alignment is a literal coupling of two individually maximally balanced shores, not an arbitrary ordering statistic.

Moreover the cross-bank size in each alignment bin is C(e/2,j)^2 / C(e,e/2) times the total cross count. Proof: every balanced column-sign pattern occurs equally often by column permutations; the number with exactly j positive signs in common with s is C(e/2,j)². This is a hypergeometric clock independent of the internal orientation choice. The 1:4:1 split at e=4 is forced.

## Exact Hamiltonian ranges at n=5,7,9
For each size we fixed representative internal tournaments and exhaustively generated all cross matrices with row sum0 and column sum±1. Every internal tournament of the required sort is relabeling equivalent at these sizes: odd3 cyclic (2 labeled), odd5 regular (24 labeled), even2 (2 labeled) and even4 near-regular (24 labeled). This was checked by elementary enumeration of all internal orientations; orbit sizes from cyclic C3,C5 and trivial even automorphism groups agree. Hence fixing one representative loses no possible path count.

Each row shows D, count of cross matrices, exact H range and number of distinct H:
- n5: D=−2: 3, 11..11, 1; D=+2: 3, 15..15, 1.
- n7: D=−4: 15, 123..137, 3; D=0: 60, 147..159, 6; D=+4: 15, 171..175, 2.
- n9: D=−4: 310, 2635..2815, 28; D=0: 1240, 2959..3071, 44; D=+4: 310, 3243..3299, 9.

These are exactly disjoint ordered bands; n9 has two entire missing intervals between consecutive alignment classes, of sizes 143 and171 in all integers (71 and85 in odd values). They are missing only within this restricted maximal-energy family, NOT in Chan–Pak's unrestricted spectrum. n9 has 81 distinct H values overall, n7 has 11, n5 has 2. The ranges are exact computer certificates from the following transparent recurrence:
- Represent each row's outgoing set by a bitmask.
- Initialize dp[1<<i,i]=1.
- For each subset S, endpoint i, and unused j with i→j, add dp[S,i] to dp[S∪{j},j].
- Sum dp[all,i].
Generate cross columns as subsets of the odd labels of sizes (o±1)/2; prune any row whose current positive count exceeds e/2 or cannot reach e/2 with remaining columns. This enumerates 6,90,1860 cross matrices respectively. All arithmetic path counts here are exact integers.

A separate systematic sample every 197th valid cross matrix for n11, fixed regular5 and one near-regular6 internal representative, from total 297200 cross matrices, gave:
 D=−6: 78 sampled, H75115..78287;
 D=−2: 678, H80091..83669;
 D=2: 674, H86539..88329;
 D=6: 78, H92019..93231.
This is only a sample, not an exhaustive band theorem at n11 or across all even6 internal classes.

Historical roots: [exact triangle deficit partitions](https://github.com/eliottcassidy2000/math/commit/c3c211f35fbf134014a240e6e69b42ace072a97d), [two reversed arcs exact Hamiltonian count](https://github.com/eliottcassidy2000/math/commit/6f99cfe015ab48c72d7b17d6e66ef0c34f162c25), [minimum carry banks recovering path multiplicity](https://github.com/eliottcassidy2000/math/commit/7a3fa3b03b9db04c59264c7c14d5c7f0982ae603). This is a sharply defined construction family organized by one relative score mark. Next target is either prove separation beyond these sizes or find honest overlap, and decide whether the construction can fill rather than create unrestricted Chan–Pak gaps.
