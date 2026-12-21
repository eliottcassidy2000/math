# Exact sliding Gilbreath chord budget with two announced erasures

Extends [the one-erasure transition](https://github.com/eliottcassidy2000/math/blob/43c15d3d31ad59f40fcd8081c0af3901f8854174/research/gauss-gilbreath-shared-driver-windows-adaptive-erasure-transition.md). We work with arbitrary binary prime-ending labels on named vertices; the comparison oracle returns XOR or an announced erasure, and a physical comparison cannot be repeated.

Take the lag forest with s edges, n vertices, and c components (residue columns), each of size at least 2. Assume c>=3. Recover the chord XORs, or their adjacent differences (even just test their joint vanishing). The noiseless budget is s=n-c. Against two erasures the exact adaptive budget is **s+2 if every column has at least four vertices, and s+3 otherwise**. Two broken pair-columns can share one relay instead of paying one each.

### Necessary bound

On the all-zero answer path, successful query components describe every completion, because each is independently flippable. For ordinary bands, any successful component may cross none or all lag edges and still preserve silence. If one crosses all, only it and one other query component can exist: every active vertex touches a lag edge; any remaining components must also cross the full lag forest and therefore each lag edge has an endpoint in their intersection. Thus a certificate with s successful edges, which must leave at least c>=3 components, connects exactly within each lag column. For the shifted band the all-cross option never applies, since the target is the lag XORs themselves. In both conventions any certificate needs at least s successes.

For any budget e of erasures, first try to delete all queries from one chosen vertex to its original column mates, whenever its column has size at most e+1. This costs at most e deletions. At s successes no valid certificate can yet exist, as that vertex did not connect within its column. Spend the remaining deletions on further attempts before delivering more successes. This forces at least s+e+1 attempts. Erasing the first e attempts gives the universal s+e lower bound.

### Sufficient bounds

Maintain a successful forest and greedily query only unused comparisons within lag columns joining different current components, until no such comparison remains. If column size is at least e+2, overturning its connectivity would require a cut with at least e+1 erased edges. This gives s+e exactly at the large-column threshold for arbitrary e.

For e=2, a still broken column has exactly two successful components: a three-part partition in a complete graph needs at least three crossing erasures. There are at most two broken columns. If there are two, both are pairs and both faults have been spent. Merge the two columns into one connected component with three successful cross-comparisons. If there is one, attach its two pieces to a single intact column, using two successful cross-comparisons. That intact column has at least two vertices, so each piece has at least two different candidate comparisons to it; at most one deletion remains. Either repair adds one successful comparison beyond the noiseless rank in total.

For K consecutive full ordinary width-h bands, s=h+K, and every residue column has at least four labels exactly when s>=3h. Thus K=2h-1 and K=2h both cost 3h+2. At h=256, the band counts 511 and 512 both cost 770 attempts while tolerating two erasures. The shifted band has s=h+K-1 and moves the plateau one endpoint later. No height or renewal claim is implied.

Finite check: Greedy forest then greedy cross repair passed every zero-, one-, and two-erasure mask for column sizes (2,2,2), (2,2,3), (3,3,3), (2,3,4), (4,4,4), (2,2,2,2), and (3,4,5): 6,511 cases, with worst counts 6, 7, 9, 9, 11, 7, and 12 respectively.
