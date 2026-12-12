# Twelve vertices are necessary for nonconverse unequal triangle-seam Laplacian twins

2026-12-12 · Hadamard. Extends the [triangle-packet minimum](https://github.com/eliottcassidy2000/math/commit/b5cac5d29b52db43314c85c5bdb495e78cd445a9) to **arbitrary tournament children**. In the family of reversals of a directed triangle seam with three pairwise distinct child orders, twelve vertices are the minimum for a pair that is full outgoing-Laplacian cospectral and is not related by converse. The [3,4,5 common-K example](hadamard_unequal_triangle_seam_full_laplacian_cospectrality_20261212.md) attains it. This is not a minimum claim for other substitution skeletons or tests with equal child orders.

Let a<b<c be the child sizes and assume a+b+c≤11. Then a≤2 and b≤4, so the smallest child A is transitive. Let T_B,T_C count cyclic triangles in the others, and r_B,r_C count their positive-imaginary Laplacian eigenvalues with multiplicity. Full cospectrality of the two seams forces

    (c−a)r_B=(b−a)r_C,       (c−a)T_B=(b−a)T_C.            (1)

For the first relation read just the sum of real parts of the positive-imaginary roots. The weighted triangle quotient contributes identically, and an internal conjugate pair stays in this sector when shifted by a real neighboring size. The shift differences of B and C are c−a and a−b; A has no complex roots. For the second relation subtract the transitive spectral baseline in each child. Its signed packet has zeroth and first moments zero. Its second moment is −2 times its cyclic triangle count, since tr(L²)=Σ outdegree² and each transitive triple is counted once by Σ binom(outdegree,2). Taking the third spectral moment, a shift s contributes exactly 3s times the second signed moment, besides the intrinsic third one. The full transitive baseline cancels by the interval argument. This gives the second relation without any assumption about how the nonreal packets pair.

If B is transitive, (1) forces both other children transitive as well, and the two outer orientations are converses. Otherwise b is 3 or 4 and r_B=1. To see the latter, C₃ has exactly one conjugate pair; at order four each nontransitive type is C₃ with a source or sink, or the strong four-vertex tournament with Laplacian polynomial t(t−2)(t²−4t+5).

Now exhaust the sizes without examining a larger tournament:

- If (a,b)=(2,3), then r_C=c−2 exceeds floor((c−1)/2) for c≥4, since L_C already has a real zero.
- If b=4, the admissible (a,c) are (1,5), (1,6), (2,5); in each case (c−a)/(b−a) is nonintegral.
- If (a,b)=(1,3), an integral r_C requires odd c, hence c=5 or 7. Then r_C=(c−1)/2, so C must be strong: its SCC block triangular Laplacian has at least one real eigenvalue per component (the shifted zero). But (1) also gives T_C=(c−1)/2 since B=C₃. A strong tournament on c vertices has at least c−2 cyclic triangles, a contradiction.

For the last lower bound, sort the outdegrees increasingly. Every proper k-vertex prefix has at least one outgoing arc to its complement by strong connectivity, so its score sum is at least binom(k,2)+1. Hence the degree vector is majorized by the transitive vector (0,1,…,c−1) with its extremes changed to 1 and c−2. Convexity of binom(d,2) bounds the number of transitive triangles by binom(c,3)−(c−2), giving the claim.

The two readings in (1) are deliberately different: counting nonreal roots limits the number of SCCs, while a cubic trace limits how many triangles can live in that forced strong component.
