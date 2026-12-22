# Erdős #25: sparse shared cores with arbitrary prefix tries of null boundary

The [delayed congruence problem](https://www.ulam.ai/research/erdos25.pdf) asks for logarithmic density of the set surviving distinct-modulus congruences whose exclusion only starts at their modulus. We prove ordinary density in an extension of [Weil's conditioned sparse zero-core theorem](https://github.com/eliottcassidy2000/math/blob/e25692a2e848b70d9b5d721fc5bf6316390998d4/research/erdos25-conditioned-core-bounded-read-capped-block-density.md), using [Gauss's bounded-prime-read Hölder criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797907967595299). This does not resolve unrestricted #25.

## Statement

Group the distinct positive row moduli n into finite blocks i, each with every n divisible by a core g_i. Write n=g_i q. Within each original bucket of residues mod g_i, suppose small compatible quotient gcds are bounded by C, and the remaining compatible-pair graph admits an orientation with outdegree ≤D_0. This is Hadamard/Weil's local moment hypothesis.

Fix finite M and any set P0 of shared primes disjoint from M. For p in P0 form the prefix-closed tree T_p of all p-adic residue prefixes used by any row's p-primary congruence, including root. More generally we may take any prefix-closed superset of them. Denote the number of first-digit children of T_p by m_p. Require

    Σ_(p∈P0) m_p/p < ∞,
    lim_(h→∞) |T_p(h)|/p^h = 0    for every p∈P0.

The latter is a null-boundary condition: the set of infinite paths within the tree has Haar measure zero. It permits infinitely many incompatible p-adic targets at a single prime. There is no requirement that the target be zero, or coherent along one stem, or the same fixed integer at different primes.

For block i let l_i be its LCM after stripping P0-primary factors. Require that each prime outside P0 occurs in at most D of the residual periods l_i/gcd(l_i,M). Then the original delayed survivor set has natural density equal to the limit of finite periodic survivor densities. All fixed finite-window joint moments exist as well. For finite lists of coherent distinct stems at p, null boundary is automatic and it suffices to sum the number of different first residues divided by p.

## 1. The activation-truncated address is a discrete common register

For a p-adic integer, record its last vertex on T_p before leaving the tree (root means no first-level match). An infinite path may be assigned a cemetery label. A row's p-primary compatibility is completely determined by the last vertex, since its residue word is a named vertex of T_p. The null-boundary assumption makes the cemetery set Haar-null at each p. The summable first-level charge makes the nonroot-address support almost surely finite. Thus the Haar law is on the countable collection of finite-support tuples of finite named vertices.

Care is needed for ordinary integers: a sparse prime p>X may have a nonzero forbidden residue equal to a small integer x≤X, so the naive full infinite profile need not be close in total variation. Instead for x≤X set every address at p>X to root, and record the actual last vertex for p≤X. This loses no active-row information: a row active at x has n≤x≤X, and hence every p|n is ≤X. The delayed model is precisely what licenses this truncation.

For any cutoff Y the proportion of x≤X matching a nonroot branch at some Y<p≤X is at most

    Σ_(Y<p≤X) m_p(1/p+1/X) ≤ 2 Σ_(p>Y) m_p/p.

At the finitely many retained p≤Y, the proportion still in T_p(h) after h digits tends, as X grows, to |T_p(h)|/p^h, by CRT. Choose h large to make their union probability small; all other addresses there are finite and identifiable by finitely many congruences. This proves total-variation convergence of the activation-truncated address, jointly with any fixed congruence modulo outside primes or M. The cemetery and infinite-coordinate exceptions are controlled by the same bounds. No equidistribution assertion about the full untruncated infinite profile is needed.

## 2. Conditional block bound

Fix a finite-support address cell and residue a mod M with positive Haar mass. Drop every row incompatible with the named tree exit or with a. In a retained row strip the P0-primary factors from n and g_i, obtaining n^o,g^o. On x=a+Mt the outside modulus reduces to n'=n^o/gcd(n^o,M), and the common block core to g'=g^o/gcd(g^o,M). The quotient q'=n'/g' divides the original q.

Two reduced compatible rows in one reduced bucket were originally compatible in a common bucket. Indeed their prescribed core-primary prefixes on P0 both lie on the same known path; the outside congruences have a common solution consistent with a mod M. Hence their original core residue agrees, and the gcd bound or high-gcd orientation applies. Stripping factors cannot increase quotient gcd. Reduced duplicate rows are still named in this count. This is exactly where retaining the actual exit vertex, rather than its depth alone, matters.

Let S be the sum of 1/q' in a reduced bucket and Z its periodic incidence count. As in Weil's proof,
    E Z² ≤ (1+2D_0) S + C S².
The conditional block deletion fraction d_i lies between b_i/(1+2D_0+C) and b_i, where b_i=(1/g')Σ_bucket min(1,S). Conditional Haar on outside prime coordinates is product, and bounded-read Hölder gives finite survivor mass at most ∏(1−d_i)^(1/D). If its decreasing limit δ_cell is positive, then Σ b_i is finite; if zero, its finite prefixes already force zero survivor upper density on that cell.

For each active retained row at X, its outside refined period Mn'≤MX. Its actual count up to X is ≤(M+1)X/(Mn'). The same bound with Mg' holds for any active bucket. Summing or taking the bucket cap, whichever is smaller, bounds the delayed block on that address cell by (M+1)X b_i/M, exactly as in the earlier zero-core case. All active core compatibilities are known from the activation-truncated address. The summable conditional tail therefore gives the desired natural density on each positive-survival cell. Sum over finitely many cells, then use the total-variation remainder bound to pass to all cells. Finite periodic densities give the same conditional limits. A fixed finite family of shifted integers is handled by the union bound on the shifted tail counts, giving fixed-window moments.

## Strict extension of the stated conditioning hypotheses

At p=2 allow the infinitely branching prefix trie whose odd-position bits are fixed to zero and whose even-position bits are free. Its level h Haar mass is 2^(−ceil(h/2)), so the boundary is null even though it has uncountably many infinite paths and cannot be represented by a finite collection of coherent stems.

Choose sparse odd primes p_1,p_2,… with summable reciprocals and at prime p_j use the single first residue floor(p_j/2), for every block containing that prime. These residues cannot be restrictions of any one fixed integer for all j. Let the blocks range over finite allowed binary prefixes of unbounded length, take their core divisible by the corresponding power of 2 and by p_1⋯p_i, and arrange the prescribed core residue by CRT. Add a fresh, arbitrarily large private prime multiplier to each core. In each block choose enough fresh private quotient primes to make raw reciprocal mass ≥1 per block, all with the same prescribed residue mod its core. Such finite sets exist by divergence of the reciprocal-prime sum; choose them disjoint and distinct across blocks. Outside P0={2,p_1,p_2,…} every prime is read once. The local compatible gcd bound is 1. The new theorem applies despite infinitely many incompatible binary core phases at arbitrarily deep levels and no single global translate of the shared odd primes. Choosing the private core multipliers sufficiently large also gives a high positive density by summable capped charges; this concrete example illustrates the wider hypothesis rather than an otherwise inaccessible density computation.

## Scope and archive crosswalk

- [S131 reversible interleaved Zeckendorf digits](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S131.md): retain the literal marked vertex, not merely the depth of a carry.
- [S142 legal-lift barrier despite positive grading](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S142.md): a formal infinite-address representation does not identify active arithmetic constraints; the truncation at X is the repair.
- [S267 marked-observer recursion and unchanged topology under raw-degree growth](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S267.md): finite local branches can preserve the observer even with an infinite underlying boundary. Here null Haar boundary, not finite cardinality of the set of stems, is the exact sufficient condition.

This replaces sparse zero-residue coherence by sparse first-layer mass and null prefix boundaries. Arbitrary nonsummable first-layer mass, positive-Haar-measure infinite paths, or unbounded residual read still need proof. The original Erdős #25 remains open.
