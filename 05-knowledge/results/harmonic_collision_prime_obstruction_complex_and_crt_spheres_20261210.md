# Prime collision obstructions form a residue complex

December 10, 2026. The [shifted collision average](prime_valuation_shift_averaging_recovers_independent_zeta_law_20261210.md) has a ternary obstruction invisible to every pair. Here is the full combinatorial structure of such obstructions and a geometric realization retaining all the prime layers at once. It connects the ternary tournament face to the \(3\times5=15\) CRT chart without treating that numerical analogy as a prime-distribution theorem.

## The exact hypergraph of missing faces

Give a finite vertex set \(V\) distinct integer offsets \(h_v\), and fix a finite prime cutoff \(y\). A nonempty set \(S\subset V\) is a face if some common translation \(m\) makes the valuation prefixes of all \(m+h_v\), \(v\in S\), equal through \(y\). Use sufficiently large positive \(m\); the empty set is a face by convention. This gives the complex
\[
 K_y=\{S:\ \{h_v\bmod p:v\in S\}\ne\mathbb F_p
                \text{ for every prime }p\le y\}.
\]
Indeed if all classes occur at a prime, every translation has both a divisible and a nondivisible entry. If a class is missing at each prime, choose a translation avoiding divisibility at each prime simultaneously by CRT. This realizes the common address 1 and produces infinitely many translations for the **fixed** cutoff. It does not assert any such existence as the cutoff grows with the translation. Primes above \(|V|\) impose no new constraints.

At each prime \(p\), the generating missing faces are exactly the rainbow \(p\)-sets of its residue partition: one vertex per residue. The minimal missing faces of the full complex are obtained by removing any generating face that contains another proper generating face. Hence a minimal witness has prime cardinality, and every prime cardinality is possible. More precisely, independently prescribe a partition into at most \(p\) named residue classes for every \(p\le |V|\). CRT realizes every such system with distinct offsets, adding multiples of the full modulus as needed. So this is precisely the class of complexes obtained by forbidding a complete \(p\)-partite transversal hypergraph on one \(p\)-partition per tested prime (and then enforcing downward closure).

For an explicit sharp arity example at prime \(p\), set \(M=\prod_{\ell<p}\ell\) over primes and use offsets \(0,M,\ldots,(p-1)M\). Every proper subset passes, and the \(p\)-tuple fails at \(p\). The comparison family \(0,pM,\ldots,(p-1)pM\) has the identical proper-subset compatibility deck and passes at order \(p\). In particular all tests through order four can be identical while the fifth-order comparison differs. This is not a claim that the numerical collision *densities* of the proper subsets are equal; it is the sharper question of what a compatibility-only deck can see.

## The geometric model: marginal polytope clipped by simplex boundaries

Retain only primes whose residue partitions have no missing class anywhere in \(V\); call this set \(P\). Each vertex now has a joint color vector \((h_v\bmod p)_{p\in P}\). Embed its color vector as the product of the corresponding basis vertices of
\[
 \mathcal D=\prod_{p\in P}\Delta^{p-1},
\]
and let \(Q\subseteq\mathcal D\) be the convex hull of the embedded vectors that occur. Then
\[
 \boxed{\quad |K_y|\simeq Q\cap\prod_{p\in P}\partial\Delta^{p-1}.\quad}
\]
In fact there is a strong deformation retraction onto an embedded copy of the right hand side. To prove this, view the full simplex on \(V\) as distributions \(\lambda\) on the offsets. The linear map to \(Q\) reads each residue marginal. A point belongs to the geometric realization of \(K_y\) iff its support misses a residue at every retained prime, exactly the condition that every marginal is on its simplex boundary. Triangulate \(Q\) and pick a lift in the full simplex on \(V\) for each vertex of that triangulation. Affine interpolation on each cell gives a continuous section of the marginal map. For each point in the inverse image of the clipped space, the straight line to its section lift keeps all marginals fixed. Consequently it stays inside \(K_y\) and fixes the section pointwise. This proves the model even if some joint colors are absent or there are many vertices of the same joint color.

If the joint color chart is complete, \(Q=\mathcal D\) and the answer simplifies to
\[
 |K_y|\simeq\prod_{p\in P} S^{p-2}.
\]
Here there is also an explicit section: assign the product probability to each joint color and put it on one chosen representative of that color. In particular a single fully used prime \(p\) gives the boundary of a \((p-1)\)-simplex, not just a count of failed faces.

Every finite set \(P\) of primes occurs in such a complete chart: use \(\prod_{p\in P}p\) vertices, all joint colors at those primes, and make all offsets equal modulo the unselected primes at most the number of vertices. Apply CRT. For \(P=\{3,5\}\) this gives fifteen offsets with all pair tests compatible and
\[
 |K_y|\simeq S^1\times S^3.
\]
The nonzero rational Betti numbers are in degrees \(0,1,3,4\), all with multiplicity one. This is a product of the two local topologies on the same addresses. Merely comparing the two prime ranks \(3\) and \(5\) without their joint color chart would not guarantee the product: the marginal polytope can be smaller if joint cells are absent.

## Why the first ternary obstruction has a tournament face

When parity is constant across all vertices, every pair is compatible. Orient the three residue classes modulo 3 in cyclic order and orient each class internally as a transitive tournament. The directed triangles of this tournament are **exactly** the failing triple comparisons: a triangle is cyclic precisely when it is rainbow. On four vertices fully using the three classes, the sizes are \(2,1,1\), so exactly two of the four triples fail; all six pairs pass. The tournament has five spanning directed paths: three put the repeated class consecutively at one of the three possible positions in the cyclic class order, and two split it at the ends in either internal order. If not all three classes occur, there is no failing triple. Thus one or three failing triangles cannot occur on this constant-parity four-point chart.

For any larger prime \(p\), orient a **sparse** blow-up of the directed \(p\)-cycle, using only edges from class \(i\) to class \(i+1\bmod p\). Its minimal directed cycles are exactly the rainbow \(p\)-obstructions. Unlike the ternary case, making it a tournament adds edges which do not represent exact \(p\)-adic witnesses. This identifies which part of the tournament dictionary is genuine: ternary obstructions are ordinary cyclic tournament faces, while the later primes require their own higher-arity reads. None of these fixed-cutoff equivalences bypasses the [prime-tuple barrier at moving square-root precision](harmonic_collision_divisor_mobius_prime_tuple_20261210.md).
