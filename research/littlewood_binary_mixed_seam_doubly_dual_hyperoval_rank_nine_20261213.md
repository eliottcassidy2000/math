# A binary mixed optimum forces a doubly dual hyperoval

This supplies a new exclusion at **binary rank nine** in the [optimal proper-coset register model](https://github.com/eliottcassidy2000/translations/commit/492fd201f7e38bf63152f71059a06da5ab92870b). The obstruction is not a new computation of the rank-four dual hyperovals: it transfers an existing complete finite-geometry classification.

## Count on every quotient hyperplane

At rank $2e+1$, assume there is an optimal mixed cover, with $e\ge2$. Use the [one-line overlap classification](https://github.com/eliottcassidy2000/translations/commit/1b75b045603e0692bdf022019bdb5171f28bf78b) and [quantization](https://github.com/eliottcassidy2000/math/commit/de1af98ccdc4c5d7d30b095cc944bd51945363c6) and quotient by the shared line. The new ambient space $Q$ has dimension $2e$. Put $q=2^e$. There are $q/2+1$ large projected $e$-spaces, pairwise disjoint away from zero; their complement away from zero consists of the points covered exactly twice by the $q$ distinct small projected $e$-spaces. Two small projections intersect in at most a line.

Fix any hyperplane $H\subset Q$, and let $b$ be the number of large spaces contained in $H$ and $r$ the number of small spaces contained in it. Since two different large spaces span $Q$, $b$ is 0 or 1. Every $e$-space not contained in $H$ meets it in dimension $e-1$; each containment adds $2^{e-1}$ more nonzero vectors than that default. The cover count on $H\setminus\{0\}$ yields
\[
 r\frac q2+q\left(\frac q2-1\right)
 = 2\left[\frac{q^2}{2}-1
    -\left(\frac q2+1\right)\left(\frac q2-1\right)-b\frac q2\right].
\]
Therefore $r=2-2b$. In particular **every three small projected spaces span the full quotient**, since no hyperplane contains three.

The smalls were already a dual hyperoval: every point in one is contained in exactly one other, and each of the $q-1$ other smalls can intersect it in at most one point, so all pairs meet in dimension one. No three meet in a point. Its orthogonal-annihilator family is now a dual hyperoval as well: any pair of annihilators meets in dimension one by orthogonality, and no triple does because the original three spaces span $Q$. This is a *doubly dual hyperoval* of rank $e$ in dimension $2e$. Equivalently its projected-hole indicator is bent: away from the trivial character its Walsh values are $q(1-r)=\pm q$, using the small-space sum and the fact that small nonzero vectors are counted twice; the trivial coefficient is $q$ too.

## Transfer at binary rank nine

At rank nine, $e=4$. Betten, Dempwolff and Wassermann's [classification of rank-four binary dual hyperovals](https://doi.org/10.1007/s00022-016-0326-2), Theorem 1.1(b) and Remark 4.1(f), counts 26 isomorphism types spanning dimension eight and finds **none doubly dual**. The sum-of-three condition above guarantees precisely that ambient span; there is no smaller-span exception to test. This rules out a binary mixed optimum at rank nine.

The 544-label optimum ($512+32$) consequently has only the two pure dimension patterns: seventeen size-32 fields, or one size-32 field and thirty-two size-16 fields. The Fourier-allowed mixture of nine size-32 and sixteen size-16 fields is impossible. Both pure patterns follow from the previous spread constructions. Together with the [rank-five and rank-seven exclusions](https://github.com/eliottcassidy2000/math/blob/2667b6a800845af9069f6320e546c0fc50644334/research/littlewood_elementary_abelian_optimal_cover_rank_five_seam_gap_20261213.md), this settles the binary pattern through rank nine, but not at every higher rank. If the general conjecture that binary doubly dual hyperovals have odd rank holds, the same reduction excludes all mixed optima at original ranks $4a+1$, $a\ge1$. Nothing here proves a prime-side inequality.
