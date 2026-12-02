# Count-preserving gluing and the missing-height fixed-point test

This develops the [divisor chamber geometry](../tournament_divisor_cubical_curvature_20261202/README.md), the [ordered-cover transport](../tournament_interval_transport_descent_20261202/README.md), and the [cubical gluing atlas](../session170_holonomy_homotopy_20261103/metagraph_topology/NOTE.md). The unconditional result is that the empty, interval and disk parameter spaces can all be realized at one common path profile by literal tournament switches, while the intrinsic topology of the tournaments changes. The contradiction argument below has a precise, still open construction hypothesis.

## 1. Two geometries and one invariant

For a tournament \(T\), use \(\mathcal T(T)\) for the simplicial complex of transitive induced subtournaments, and \(Q_T(x)\) for the ordered path-cover polynomial (the count of covers in \(x\) named slots, allowing empties). The topology of a **parameter space of edits** is a different object from \(\mathcal T(T)\).

For the ordered join \(T\to U\) one has the simultaneous exact rules
\[
 \mathcal T(T\to U)=\mathcal T(T)*\mathcal T(U),\qquad
 Q_{T\to U}(x)=Q_T(x)Q_U(x),\qquad
 H(T\to U)=H(T)H(U).
\]
Every selected transitive set splits by block, and every slot path splits into its part in \(T\) followed by its part in \(U\); the converses give the inverse constructions. With \(Q_\varnothing=1\) the empty-vertex complex \(\{\varnothing\}\) is the join identity. A transitive \(k\)-site block gives a simplex and multiplies \(Q\) by \(x^k\) without changing \(H\) or the normalized profile \(Q_T(x)/x^{|T|}\). In particular transitive two and three site blocks supply an interval and filled triangle, both of height one. This is an exact way to change topology without spending any ordinary count, though these triangles are not themselves the divisor disk.

For a more discriminating control, the five-site boards
\[
 A=(16,1,3,7,14),\qquad B=(20,1,2,7,14)
\]
are both strong, differ only at arc \(\{0,2\}\), and have the same **entire** profile \(x^5+6x^3+2x\). The replay independently gets \(H=9\) and \(Q(2)=84\) on both; these determine the two lower coefficients by the [odd-cycle expansion](https://arxiv.org/abs/2307.05569). After deleting apex 0 the remaining transitive order is \(4,3,2,1\). Its apex comparison word is 1000 in \(A\) and 1010 in \(B\). A subset lies in the apex link iff its comparison subsequence has no inversion 10. For 1000 the link is a simplex and an isolated vertex. For 1010 the permitted edges in positions \(1,2,3,4\) are \(13,23,24\), a path, with no triangular face. In each case \(\mathcal T\) is the base simplex with an apex cone attached along that link, hence homotopy equivalent to the link's suspension. Therefore
\[
                     \mathcal T(A)\simeq S^1,\qquad
                     \mathcal T(B)\simeq *.
\]
Yet every homogeneous exterior measures exactly the same Hamiltonian count on \(A\) or \(B\), by our [returning-visit theorem](../tournament_holography_exact_reentry_20261202/README.md).

Joining \(k\) independent copies gives a physical \(k\)-cube of single-arc switches, all with profile \((x^5+6x^3+2x)^k\) and height \(9^k\). The intrinsic complexes at its corners range from \(S^{2k-1}\) (all \(A\)) to contractible (any \(B\)). If one only preserves \(H\), replacing any factor by an ordered join of two directed triangles gives it the same count 9 and sphere \(S^3\). Consequently for the same \(9^k\) one gets each odd sphere dimension from \(2k-1\) to \(4k-1\) in steps of two, as well as a contractible complex. Thus even at one exact height ordinary topology is highly nonunique.

For \(k=4\) the 16 actual boards furnish the full cube of prime-token choices. For the mixed shape \(p^2qr\), take the sorted chamber on the two \(p\)-bits, triangulate it by its chains, then take the link of the diagonal. This supplies the actual **divisor disk as a parameter subcomplex**, all ten labelled corners carrying the same exact profile and ordinary height \(9^4\). Use a three-bit face and the same construction for the \(p^3\) interval; use a one-bit face for the \(p\) empty link. Unused coordinates stay fixed and all boards still have 20 vertices. Hasse edges of the parameter complex are real single-arc edits; a chain-comparability edge that skips ranks stands for several commuting edits, not a new physical arc reversal. Precisely here gluing, unfolding, and adding the right simplicial faces can change topology without changing a single path count.

## 2. A relative parity contradiction, and its actual missing input

There is a finite fixed-point criterion which does **not** require the switch edges to make unit gains. Fix an odd target \(N\). Suppose we can build a finite simplicial pair \((K,L)\), with \(L\) a full induced subcomplex, such that:

1. Its vertices carry actual tournament witnesses; \(K\) has a simplicial involution preserving \(L\).
2. The height labels outside \(L\) are exchanged between \(<N\) and \(>N\) by the involution, if no label equals \(N\).
3. The relative Euler characteristic \(\chi(K,L)\) is odd, and every simplex outside \(L\) stabilized setwise is fixed **vertexwise**.

Then there is a vertex outside \(L\) of height \(N\). For a contradiction suppose \(N\) missing. The involution freely pairs the vertices outside \(L\) because their signs are exchanged. An invariant simplex outside \(L\) must contain a vertex outside \(L\) by fullness, which condition 3 would fix. Thus all relative simplices are paired, making their alternating count even, contrary to condition 3. One convenient way to ensure the vertexwise clause is a complex of chains with an **order-preserving** involution on the underlying finite poset: a bijection preserving the order of a single finite chain fixes it vertexwise. Exact numerical complementarity \(H(v)+H(\iota v)=2N\) is sufficient but not needed; only side exchange is required.

This isolates one possible Chan–Pak contradiction. By the [prime and septuple reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md) and the three fixed witnesses at 49, 63 and 343, it would suffice to build these witnessed relative pairs for every eligible prime and seven times an eligible prime. The [balanced \(p^2qr\) reduction](../chanpak_ternary_buckets_20261122/DIVISOR-TYPES.md) gives an alternative simultaneous target at \(21p^2\) if the vertex labels additionally retain exactly three nonsingleton SCCs. This is a precise construction target, not a proof that the necessary complexes exist.

The three chamber types explain why the markings matter. The \(p^3\) interval with its two endpoints as boundary has relative Euler characteristic \(-1\); the mixed divisor disk with its boundary hexagon has relative Euler characteristic \(+1\). Their parity is right, but their natural **complement** reverses the order and may invert a simplex. On the interval it fixes the edge as a set and swaps its ends. On the mixed disk, complement followed by \(q/r\) swap has \(4,15,12\) relative simplices in degrees \(0,1,2\). Its fixed relative counts are \(2,1,4\): the central edge \(p\!-\!pqr\) is inverted, and each of the four fixed triangles exchanges two vertices. The two fixed divisor vertices \(pq,pr\) do not certify fixed tournament witnesses after lifting the quotient; they are precisely where [the chord swap can change the height](../tournament_divisor_cubical_curvature_20261202/README.md). At the 5 and 9 lifts the numerical center 7 is absent, and joining the directed triangle gives the same issue at 21. Barycentric subdivision can make an action vertexwise on its stabilized simplices, but the new barycenter is an interpolated configuration, not an actual tournament; it cannot supply the missing label in the proof.

That is both the obstruction and the useful design rule: **prove odd relative Euler characteristic on the actual witness space, after preserving the markings, not merely on its folded parameter disk.** The current construction preserves counts across very different topologies and diagnoses why the natural complement does not yield Chan–Pak. What is still needed is an involution, coherent on the witnessed vertex data, that really exchanges the two sides of each prime or septuple cut.
