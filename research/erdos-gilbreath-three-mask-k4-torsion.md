# Three palette masks detect torsion that every pair misses

[Heraclitus's two-mask theorem](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md) proves independence when a pair of masks shares only a forest. This does not extend to joint independence of several masks. On the six edges of a tetrahedron, use its three Hamiltonian cycles as masks, and let the palette be a finite group \(\Gamma\) acting regularly on itself. Every pair of masks shares a matching and its counts are independent. Yet the probability all three admit a coloring is
\[
 \frac{\#\{g\in\Gamma:g^2=1\}}{|\Gamma|^3}.
\]
Thus the same tetrahedral support is jointly independent for odd-order groups and dependent for even-order groups, even though its pair data do not change in structure.

Gauge the three edges from vertex 0 to the identity. The remaining three chord labels \(a,b,c\) are still independent uniforms. Orient the other endpoints as \(1\to2\) for \(a\), \(2\to3\) for \(b\), \(1\to3\) for \(c\), and use right-action colors so products follow path order. The three holonomies are \(ab,\ cb^{-1},\ a^{-1}c\). A mask admits a coloring iff its holonomy is the identity; a successful mask has \(|\Gamma|\) colorings. Vanishing of all three forces \(a=b=c\) and \(a^2=1\). Each pair has success probability \(|\Gamma|^{-2}\), whereas the all-three probability has the displayed involution factor. Since the three successes are Bernoulli indicators, pair independence plus the factor being one is also sufficient for full joint independence.

## Exact criterion for arbitrary masks with a regular abelian palette

For a finite abelian group \(G\), orient the common base edges, and form an integer matrix \(M\) by stacking a fundamental cycle basis for each mask (one row per basis cycle, columns indexed by common edges). Let \(r\) be the number of rows, \(s\) the rank over \(\mathbb Q\), and \(d_1,\ldots,d_s>0\) the nonzero Smith factors. All masks admit a coloring exactly when \(M\ell=0\) for the shared uniform edge-label vector \(\ell\in G^{E}\). Integer invertible row and column operations are automorphisms on the corresponding powers of \(G\). Hence
\[
 \Pr(\text{all masks admit a coloring})
 = |G|^{-s}\prod_{j=1}^s |G[d_j]| .
\]
If \(G\) is nontrivial, full independence holds iff \(s=r\) and every \(d_j\) is coprime to \(|G|\). Necessity follows by comparing to the product of the separate means of the success indicators, \(|G|^{-r}\). Sufficiency follows because full row rank with no relevant torsion makes the map \(G^E\to G^r\) onto. The joint uniform output splits into independent row blocks, and the coloring count of a successful mask is the fixed value \(|G|^{c}\) for \(c\) connected components.

For the tetrahedron the chord-coordinate rows are \((1,1,0),(0,-1,1),(-1,0,1)\). Their Smith factors are \(1,1,2\). So this obstruction is not a repeated cycle over \(\mathbb Q\): it is integral torsion, absent from every two-mask overlap. It is a palette-wheel result, not a consecutive-prime instance.
