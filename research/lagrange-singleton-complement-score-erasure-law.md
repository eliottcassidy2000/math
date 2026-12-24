# Exact erasure law for the singleton/complement score slice

Use the [score-slice register](https://github.com/eliottcassidy2000/math/commit/408d47a3cf24837c54c0915bf09e096cb002981b) with real unrestricted d,K, K skew, m≥3. Let the first endpoint have one plus sign at i and the second endpoint one minus sign at j. The m² physical reads take the form
R_ij=(z_i+z_j)/2+A_ij,
where z_i=2Σd−4d_i and A_ij=4K_ij−2(k_i−k_j), k=K1. The change of coordinates is invertible: Σz=(2m−4)Σd and A1=(4−2m)k. The z and the skew A are independent real parameters of the model.

## Arbitrary erasures

Draw an undirected edge ij iff both directions survive, and pin vertex i iff the diagonal read survives. Then the exact nullity is
(number of unordered pairs with neither direction) + (number of unpinned bipartite components of the mutual-read graph),
counting an unpinned isolated vertex as bipartite.

Indeed a mutual pair gives z_i+z_j, and a diagonal fixes z_i. The homogeneous equations force alternating signs along edges, with odd cycles or pins forcing zero. Once z is chosen, each pair with at least one read fixes its skew parameter uniquely. A pair with neither read has one free parameter. The statement applies to real linear registers and is not a claim that all invisible differences come from tournaments.

## Optimal reads with one known erasure

In a fixed bank, every unordered pair must be queried in BOTH directions; if a pair is only queried once, erasing that read leaves its free skew parameter. For m≥4, taking precisely those m(m−1) off-diagonal reads works: the mutual graph after one erasure is K_m with at most one edge missing, hence connected and nonbipartite. For m=3 add one diagonal, giving exactly seven fixed reads: after an off-diagonal erasure the remaining mutual path then has a pin.

For adaptive scheduling the exact worst-case budget is m(m+1)/2+1. Query any optimal no-erasure basis; if one read is erased, append a surviving row independent of the remaining basis. Such a row exists by the full-bank one-erasure property. One erasure at the first read is a dimension lower bound, even for adaptive policies by inspecting the zero transcript. No coordinate is reread.

The full bank has minimum nonzero Hamming support two: the one-erasure test excludes support one, and changing a single named skew entry gives exactly its two opposite coordinates. Thus two adversarial erasures or one unknown wrong answer cannot always be corrected, even with the full bank. One unknown wrong answer can be detected.
