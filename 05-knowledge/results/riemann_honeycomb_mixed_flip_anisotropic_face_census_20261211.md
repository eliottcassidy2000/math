# The mixed flip census recovers all three honeycomb chain lengths

The [arithmetic-progression switch census](https://github.com/eliottcassidy2000/math/blob/7da3d8d2a9d170a86c132bab649cd6215b746ac3/05-knowledge/results/kaczynski_honeycomb_arithmetic_progression_mixed_optimal_switch_census_20261211.md) counts optimum switches of the thin cover with shifts −1,0,1. Keep the actual three chain lengths ℓ₀,ℓ₊,ℓ₋≥2 rather than setting them equal. At even width N=2k≥4 the two face boundary lengths have an exact anisotropic law. **Their unmarked joint histogram recovers the unordered three lengths. For k≥3 it also identifies the rung length ℓ₀**, even when some lengths coincide. The two diagonal directions can be exchanged by reflection.

Write P=ℓ₀+ℓ₊+ℓ₋ and Δ=ℓ₊−ℓ₋. The sum of the two perimeter lengths is constant

    T = 4kP−6k+6,

since the old occupied graph has 2k(P−1) vertices, k+1 are flipped away from that sheet, and a two-tree residual of V vertices contributes perimeter 2V+8.

## The two types of optimum

Choose uniformly among the (3k²+2k)2^(k−1) labelled optima.

* In the one-skeleton-tree case, the other physical tree is the interior of a unique chain whose endpoints were both flipped. Its face perimeter is 2ℓ_c+2, and the other is T−(2ℓ_c+2). The absolute counts for c=0,+,− respectively are
    
      2k·2^(k−1), k²·2^(k−1), k²·2^(k−1).
    
  In fact the case of a double-empty column gives a flipped rung. In the case with no double-empty column and precisely one surviving S-to-S link, the other paired link has both ends flipped; it is one of the two diagonals. Reflection or swapping A and B exchanges them and preserves the switch count.

* In the two-skeleton-tree case, mark either missing seam uniformly and read the tree immediately after it. There are k²2^(k−1) switches of this type, with a uniform number t∈{0,…,k−1} of intact rungs in the marked tree. The face of that tree has length

      L(t,E) = 2P + 2t(2P−3) − 2EΔ,

  and the other has length T−L(t,E). At t=0 or k−1, E=0. For interior t the three values E=−1,0,1 have probabilities 1/4,1/2,1/4. Forgetting the seam mark just makes the pair unordered.

## Why only the endpoints read the anisotropy

A component bounded by two missing seams occupies an alternating sequence S−I−S−⋯−I−S of surviving single sites S and double rungs I. Its u=3t+1 surviving skeleton vertices have t internal rung edges. Every internal S has two neighboring I columns and contributes exactly one internal edge of each diagonal type, irrespective of its color. Only the first and last S contribute unpaired diagonal edges. When both components have a rung, the two endpoint labels within a marked component are independent fair bits: each missing seam forces equal labels across that seam (so both disjoint boundary links are absent), and otherwise does not constrain them. Their two diagonal contributions give e₊=t+E and e₋=t−E, with the stated E law. If one component is a singleton S, its label matches both endpoints of the other component. Those endpoints then contribute opposite diagonals, so E=0 on both sides.

For each edge color c there is one edge of that color incident to each surviving vertex. Thus the number of length-ℓ_c chains incident to this component is u−e_c, where e_c counts its internal skeleton edges of that color. Each such chain adds ℓ_c−1 physical sites. The physical component size is
    
    u(P−2) − t(P−3) − EΔ = t(2P−3)+P−2−EΔ.
    
Its face perimeter is twice this size plus four, giving L(t,E).

## Inverting the histogram

At known k, the constant T recovers P. Every one-chain face lies strictly below 2P because the two other lengths are at least two. Every face in a two-skeleton-tree switch has perimeter at least 2P by the explicit formula. Thus precisely the atoms below 2P give the multiset of chain lengths via (L−2)/2. After a common normalization their atom weights are 2 for the rung and k for either diagonal, adding weights when lengths coincide. At k≥3 the unique atom whose weight is 2 modulo k identifies the rung; at k=2 all three weights coincide, as expected. No embedding or junction labels are needed for this inversion.

An exhaustive flip-subset replay at N=4,6,8,10 checked the entire unordered pair histogram for (ℓ₀,ℓ₊,ℓ₋)=(2,3,5),(4,4,4),(2,7,11), treating every doubly flipped chain interior as its own physical component.
