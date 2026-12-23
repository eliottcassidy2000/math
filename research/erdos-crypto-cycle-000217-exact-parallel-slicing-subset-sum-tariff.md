# Exact parallel hyperplane slicing is a subset-sum packing problem

Cycle 61/223. [Source 217](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound) considers arbitrary normals. This theorem is exact for one fixed parallel direction and does not claim an improvement for arbitrary hyperplane arrangements.

Let hyperplanes on the binary cube be a·x=t, all with the same nonzero normal. If any a_i=0, some cube edges cannot be sliced at all. Otherwise reflect coordinate signs to assume all a_i>0. Write a=min_i a_i and choose one index j with a_j=a. Let S be the distinct subset-sums of all weights except a_j.

## Theorem
The exact minimum number of parallel slicers covering every edge is the maximum cardinality of an a-separated subset of S (differences between successive selected points ≥a). Equivalently it is the interval stabbing number of the open intervals {(s,s+a):s∈S}. In particular if all weights are integer multiples of a, it is **exactly |S|**.

Proof. The intervals of possible strict slicing thresholds for edges in direction j are exactly (s,s+a). Every other edge interval (u,u+a_i) contains one of these shortest-edge intervals: if the fixed j-bit is zero, flip j upward from the lower endpoint; if one, flip j downward from the upper endpoint. Since a_i≥a, the contained shortest interval is inside the larger one. Thus it suffices and is necessary to hit all shortest intervals. Pick the leftmost remaining start s and a threshold sufficiently close to s+a from below to hit every remaining interval whose start is <s+a; the finite strict inequality permits this choice. Remove them and repeat. The selected smallest starts are pairwise a-separated, and the corresponding open intervals are disjoint (even when endpoints touch). Each requires its own slicer, proving optimality. With weights integer multiples of a all distinct starts are a-separated, proving the last statement.

## Consequences and explicit dictionaries
The usual monotone cube chain has n open edge intervals with disjoint interiors along the increasing total, so every parallel bank needs at least n. Equal weights attain n. Powers of two as weights give 2^(n−1) distinct starts. Both counts follow as literal subset-sum registers.

For integer normal weights minimum1, with r+1 coordinates of weight1 and s of weight b≥1, choose a unit coordinate as the distinguished minimum. The starts are the union over j=0,...,s of [jb,jb+r]∩Z. The exact count is r+bs+1 if b≤r+1 (continuous interval), otherwise (r+1)(s+1) (disjoint integer blocks). At equality b=r+1 the two formulas coincide.

For the Fibonacci normal (F_1,...,F_n)=(1,1,2,3,5,...), n≥2, all subset sums of the remaining weights fill [0,F_(n+2)−2], by the elementary no-gap rule: each new weight is at most one beyond the range of previous sums. Hence the exact number of parallel slicers is F_(n+2)−1. This is a literal Zeckendorf/Fibonacci threshold geometry, not a claim about arbitrary tilted arrangements or its optimum.

Historical joins: [Zeckendorf refuel sibling kernels and observer obstructions](https://github.com/eliottcassidy2000/math/commit/f106150cee7b6ab2cf1d7703358bda9f2b8777f5), [Roth subset-sum structural synthesis](https://github.com/eliottcassidy2000/math/commit/00e36602afd7683761c3ce12ced5606a0df172d9), [Collatz Zeckendorf branching bound](https://github.com/eliottcassidy2000/math/commit/69f6b3903f49f6170cc887f5047234856c66e98d). Peer Cauchy's two-normal slicing theorem counts optimal mixed banks for an equal-modulus 2D quotient. Our single-normal arbitrary-weight result identifies the exact one-dimensional subset-sum information register instead. No arbitrary-normal lower bound or general Roth proof is implied.
