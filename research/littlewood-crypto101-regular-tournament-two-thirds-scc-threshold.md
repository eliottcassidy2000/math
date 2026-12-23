# Sharp two-thirds SCC centroid threshold for all regular tournaments

Ordered session 142/223; manifest 000101-quantum-advice-collision-bound (manifest only, no cryptographic attack work). Independent tournament theorem following the n9 centroid census 100.

Let T be regular on n=2r+1 vertices, and write S for a j-subset, U its deleted complement, k=n-j. Suppose S is not strongly connected. There is a nonempty partition A→B of S (take a leading union of SCCs); set a=|A|, b=|B|. Counting outgoing arcs from A gives
ar = C(a,2)+ab+e(A,U) >= C(a,2)+ab,
so n>=a+2b and b<=k. Counting incoming arcs to B likewise gives a<=k. Consequently j=a+b<=2k, or j<=2n/3.

**Theorem.** For every regular tournament, every induced subset of size j>2n/3 is strongly connected. At j=2n/3 (when integral), the top-SCC centroid is still uniform across all vertices, whether or not some induced subsets are nonstrong.

## Equality structure
At j=2n/3, write n=3k. Every nonstrong j-set has a=b=k, and both preceding arc inequalities are equalities. Thus there are no arcs A→U and no arcs U→B: the full tournament is a cyclic module inflation A→B→U→A, each part size k. Equal global degree gives equal inner degree (k-1)/2, so all three blocks are regular and strongly connected (a regular tournament cannot have a proper unidirectional cut). Necessarily k odd.

This three-block partition is unique, up to cyclic ordering: every proper module is contained in a single block. Indeed a module meeting two blocks must contain the third in full, since any outside vertex there sees its members in opposite directions. This in turn forces the entire first and second blocks by the same argument. Therefore any competing partition into size-k modules is the same.

Conversely a cyclic join of three equal regular blocks has exactly three nonstrong 2k-subsets: unions of two whole blocks. Each such induced tournament has one top block of size k and one bottom block. Every other 2k-subset is strong by the preceding characterization and uniqueness.

For the j=2k top-SCC centroid, begin with the uniform allocation on every j-subset. In the cyclic join the three exceptional subsets change each vertex's mass by +1/(2k) once (its own block on top), -1/(2k) once (its own block on bottom), and zero on the third (its block absent). These cancel exactly. Thus the centroid remains uniform at every j>=2n/3.

This proves the surprising high-size flatness seen in the complete n9 census without enumeration. The strict strong-connectivity threshold is sharp for all n=3k odd via the cyclic join of any regular blocks, including iterated C3 carousels. Uniformity cannot in general extend one size below: at n9, j5 has 11 nonflat regular isomorphism classes (100).

Three roots: the old 3+1 cyclic-module/ternary structure, regular tournament metagraph duality, and prior Gilbreath first-hit boundary versus eventual equality. Here a sharp deletion boundary forces a genuine three-block geometry, and the three exceptional pieces cancel exactly in the aggregate measurement.
