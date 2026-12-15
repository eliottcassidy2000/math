# The affine peeling depth gap exists at every flat dimension

Extend the [three-plane example](https://github.com/eliottcassidy2000/math/blob/6ddaed50044066ddac53ccf481bea8479342a257/research/gilbreath-parity-two-savings-affine-peeling-and-equal-moment-pair.md). For every k≥2 and t≥3 there are two accepting sets on n=tk+ceil(log₂t) bits with exactly t·2^k points and identical parity moments through order k. Both have Boolean degree n−k, but their optimal adaptive parity depths are n−k and n−k+1.

Split the first tk coordinates into t k-dimensional blocks U_i and write W for their direct sum. In each block mark its first unit vector e_i. The first set S is the disjoint union of P_i=e_(i+1)+U_i, indices cyclically modulo t. Indeed if two such flats met their offset difference would be in U_i+U_j. That would require i+1=j and j+1=i, impossible for t≥3. The second set S' translates each P_i by its own distinct tag in the remaining ceil(log₂t) coordinates. These tags give a parity tree of depth at most n−k: read the tag, then test one flat of dimension k.

## Why every alternative partition of S is stuck

The order-j squarefree parity moments of an affine k-flat vanish for j<k. For j=k, if the direction basis is u₁,…,u_k, its coordinate moments are precisely the coordinates of u₁∧⋯∧u_k. Substitute the k free binary parameters: summation extracts their complete product, which is the corresponding k×k determinant over F₂ and is independent of the offset. Thus through order k the two sets agree; their order-k moment tensor is M=Σ_i ∧^k U_i, taking the standard volume vector in each block. Since all lower moments vanish, the degree is n−k: summing against a degree-j squarefree monomial gives the complementary coefficient plus higher ones, so this follows by induction over j≤k.

Contractions of M by (k−1)-fold covectors span W. To get a coordinate vector, contract against the duals of its k−1 companions in the same block. This kills the other blocks because k≥2. In any proposed partition into affine k-flats, every such contraction lies in the sum of the proposed directions. All proposed directions lie in W since S lies there. So the direction sum is W for *every* partition, and every offset lies in W as well. The quotient cannot split it. By the affine peeling criterion there is no tree of depth n−k for S.

## One extra query is enough, uniformly

Split each P_i into two (k−1)-flats by its own first coordinate, retaining all other axes in its block. Quotient by the sum of these smaller directions. The resulting 2t addresses, besides their zero tag coordinates, are e_(i+1) and e_i+e_(i+1). They are distinct: the singletons identify their own index, and the undirected edges of a simple cycle of length t≥3 are all different. Read the quotient label, reject if it is absent, and otherwise check the named flat. Each path uses at most n−(k−1) queries (in fact the quotient check already decides this construction). Thus S costs exactly one more read than S'.

The obstruction is not a shortage of affine pieces or a mismatch in all low-order moments. The sum of directions fills the entire live space, leaving no separating query until one actual within-block direction is released. This generalizes the four-vertex marked-XOR lesson to arbitrary rank; it concerns the affine read model, not a bound for prime-gap heights.
