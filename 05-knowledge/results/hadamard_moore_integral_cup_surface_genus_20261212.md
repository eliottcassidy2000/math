# Integral intersections and the optimal surface genus of Moore pentagon cells

Use the Moore pentagon complex X from the [ordered return calculation](https://github.com/eliottcassidy2000/math/commit/372c88a4b9336ba6e26d74a4a61988e9ac2901d1). Here we keep its H₂ classes and ask what surfaces can actually realize them. The answer is not determined by their scalar pentagon length: some classes are carried by tori, others require genus two.

## The rooted cell bases

A depth-two BFS tree of the original graph has k=|E|−|V|+1 cotree edges. Replace the neighbor cliques by stars for the incidence calculation. If the complex contains only clique triangles rather than filled higher simplices, each such 2-skeleton can contribute spherical H₂ classes. The results below concern the **incidence-star pentagon complex**, or equivalently the quotient of H₂ by these local clique-sphere classes. The clique replacements are valid on fundamental groups.

In the double graph, collapse the two lifted trees and one lift of a chosen cotree edge. Each fundamental-pentagon square now has as its word the two lifts of its particular cotree edge (one of which has just been collapsed for the chosen edge). Using these k cells successively eliminates one edge each. The resulting presentation complex has k−1 free one-cells before the nonfundamental pentagon attachments; these remaining cells have zero cellular boundaries. They give an integral H₂ basis. The abelianization basis is the zero-sum lattice L inside Z^k, with g_i g_a represented by e_i−e_a, for any fixed anchor a.

The class for a nonfundamental pentagon with cotree sequence (a,i₁,…,i_(2g)), in order of traversal, is represented by the oriented polygon whose paired sides read the 2g letters
  
  z₁ … z_(2g) z₁⁻¹ … z_(2g)⁻¹,
  
where z_j=(g_(i_j) g_a)^((-1)^j). This follows by pairing consecutive letters in the doubled odd word; signs of individual old edges do not matter once their fundamental squares have been imposed. The paired polygon has one vertex, 2g edges and one face, hence is a connected orientable closed surface of genus g. Map its named edges to these loops in X, and its face to the relator disk. This maps its fundamental class to the basis cell, up to sign.

## The integral cup product sees the difference

The 2g images of its one-dimensional generators e_(i_j)−e_a are linearly independent and span a direct summand of L. Thus the pullback on integral H¹ to this surface is onto. Its intersection form is nondegenerate of rank 2g. By naturality, the cup form (α,β) ↦ ⟨α∪β,[P]⟩ on H¹(X) has rank exactly 2g for this basis class. Any other oriented surface representing the same class has first cohomology rank at least 2g, and so needs genus at least g. This proves the minimum genus, not just an upper bound from the displayed word.

The entire product ∧²H¹(X)→H²(X) of the reduced complex is split surjective over the integers. To see this, let λ_e be the edge-coordinate functional on L. In the surface polygon, evaluation of λ_e∪λ_f is zero unless both edges occur as cotree entries, and is ±1 if they are two distinct cotree entries. For entries other than the anchor, every distinct pair of the paired sides interlaces, giving sign ±1 in the exterior area of the polygon; for either entry equal to the anchor, simply choose a different anchor within the same pentagon. A nonfundamental pentagon has at least three cotree edges, two of them disjoint. Such a pair occurs in at most one pentagon: a pentagon through both requires a cross-edge between their endpoints, which is unique by girth five, and the last two-edge connection is unique by the Moore property. So the pair supplies an integral dual product supported on just that basis cell. This is a cup-product interpretation of the private commutator pivot.

## Counts

The root-through pentagons are the fundamental ones. The pentagons not through the root have either three cotree edges (one parent and four leaves) or five (all leaves). For the first type, choose the branch of the parent, two other branches, and a starting leaf at the chosen parent. Follow the perfectly matched branch itinerary A→B→C→A, using one fixed direction through B,C for counting. It cannot return to its initial leaf (girth), and its two ends close through A's parent. This is a bijection, giving 3(d−1) binom(d,3)=d(d−1)²(d−2)/2 torus classes.

Subtract these and the k fundamental pentagons from |E|(d−1)²/5. The remaining number of optimal-genus-two basis classes is d(d−1)²(d−2)(d−3)/10. Thus the (torus, genus two) counts are (6,0) for Petersen, (630,504) for Hoffman–Singleton and conditionally (4,915,680,53,089,344) at degree 57.

These are literal integral pairings obtained after gluing a given finite graph. They do not posit a positivity theorem or an arithmetic surface.
