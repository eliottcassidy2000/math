# One scalar reads three orientation bits per ternary scale

December 10, 2026. [Euler's three-query ternary comb](https://app.slack.com/archives/C0CR5PHT4LR/p1796881885004349) can be made into a **single** two-mark fourth-coefficient query. The code is base nine: three hidden signs at each scale have positive coefficient magnitudes proportional to \(135,270,544\), and successive scales multiply by 9. Alternating the probe geometry keeps the outer coefficient from cancelling.

Fix a sufficiently large odd integer \(S\). Start with a regular carousel of order \(S\) as terminal child. At level \(i\) take the previously built comb \(C_i\) of size \(s_i=S3^i\), add two fresh carousels \(A_i,B_i\) of that same size, and glue them along a directed triangle. After \(k\) levels the tournament has \(n=S3^k\) vertices.

The joint data (labeled cyclic triples and one-mark spectral measurements) leave exactly \(3k+1\) independent bits: the \(k\) outer quotient signs, the \(2k\) side-carousel signs, and the terminal sign. For this family the Gram identifies each triple partition recursively by the [separated eigenspace criterion](tournament_ternary_gram_fiber_and_optimal_two_mark_batch_tomography_20261210.md). Each carousel is indecomposable: an internal module of a regular tournament is itself regular, and a proper nonsingleton regular module would contain a cyclic triple. Some outside vertex would then have that triple entirely in its out- or in-neighborhood, whereas both neighborhoods in a carousel are transitive. The [cyclic-triple reconstruction theorem of Boussaïri, Ille, Lopez and Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) therefore determines each labeled carousel up to converse. Every listed choice does preserve both data sets: the regular block Gram splitting preserves the spectral data, and any quotient triangle or a whole carousel can be reversed without changing cyclic triples. This proves exactness of the joint fiber here without requiring the joint theorem for arbitrary tournaments.

## The alternating geometry

A two-mark query with binary neighborhood masks \(u,v\), after the known score correction, returns \(u^{\mathsf T}Kv\).

For each even level \(i\), take the fractions of vertices selected by \((u,v)\) in its side blocks to be
\[
 A=(.05,.27),\qquad B=(.16,.34)
\]
multiplied by \(s_i\) and rounded down coordinatewise. At odd levels interchange the two coordinates in both blocks. Inside each carousel place the two selected intervals disjoint and consecutive, with the \(u\)-interval followed by the \(v\)-interval. Their combined length is at most \((s_i+1)/2\), so all comparisons from the first to the second are forward. The absolute coefficients of the two internal signs are then \((135/10000)s_i^2+O(s_i)\) and \((544/10000)s_i^2+O(s_i)\).

Write \(T=A+B=(.21,.61)\), \(T'=(.61,.21)\). At even levels the target proportions inside the chain child are \(c=(T+3T')/8=(.255,.155)\); at odd levels use its transpose \(c'\). These are the steady alternating proportions because \(T+c=3c'\) and \(T'+c'=3c\). At the terminal child, initialize the two counts to the floors of \(S c\). With all the later rounding the chain-child counts differ from the target \(s_i c\) or \(s_i c'\) by only \(O(i+1)\): errors add by at most an absolute constant each time one new pair of side blocks is included.

For a reference quotient \(A_i\to B_i\to C_i\to A_i\), the coefficient of its sign is
\[
 \det(A^{\rm counts}-C^{\rm counts},B^{\rm counts}-C^{\rm counts}).
\]
This is just the sum of the three alternating products of the two mask sizes on the quotient edges. In even levels the determinant of the corresponding proportions is \(-270/10000\); its sign reverses at odd levels. The absolute coefficient is therefore \((270/10000)s_i^2+O(s_i(i+1))\).

The terminal carousel can be given a nonzero coefficient of absolute value \(O(S)\) with the prescribed counts. Both fully forward and fully backward interval placements exist since the two interval sizes sum to less than \((S+1)/2\). Interpolate between these placements by transpositions of labels in the two masks, maintaining their cardinalities. Each transposition changes at most \(O(S)\) terms in the bilinear sum. At the sign crossing there is a nonzero value of size \(O(S)\); choose that placement. It affects later levels only through the two counts, which have not changed.

## Why this one integer is injective

Order the weights by level, smallest first, and within each level use \(135,270,544\), adjusting the sign convention for the middle weight if necessary. In units of \(s_i^2/10000\), the sum of the ideal weights on all smaller levels is at most
\[
 \frac{135+270+544}{9-1}=118.625.
\]
Thus each weight strictly exceeds the sum of all earlier weights, even for the second and third weights within its level:
\[
 135>118.625,\qquad
 270>135+118.625,\qquad
 544>135+270+118.625.
\]
The margins are fixed positive constants. The errors in any weight and in the sum of preceding errors are \(O(s_i(i+1)+S)\), uniformly across levels using geometric growth. Relative to \(s_i^2\) these errors are \(O(1/S)\), so taking \(S\) sufficiently large preserves every strict inequality.

A signed sum of positive superincreasing weights uniquely determines its signs: the highest differing weight cannot be canceled by all smaller ones. Thus the **one scalar** separates every board in the joint fiber. Zero extra reads could not separate a nontrivial fiber, so one is exact. This packs \(3k+1=(3/\log_2 3)\log_2 n+O(1)\) hidden bits into a readout whose absolute magnitude is at most \(n^2\). The quadratic scale of comparison counts is what makes the base-nine code possible; alternating the masks is what lets it survive all the gluing.
