# The folded controller tournament

The [score and mirror atlas](README.md) gives global rules for the metagraph. This is an exact local grammar for a *blue* port. Fix the reversing involution α and name its k two-element orbits i±; at odd order there is also one fixed center. All orientation signs below are relative to the indicated direction.

Between two pairs i,j the four comparisons are governed by just two signs, a = sign(i+→j+) and b = sign(i+→j−). Anti-equivariance gives the entire 2×2 matrix

    [ a   b ]
    [-b  -a ].

If a=b, the first endpoint i controls the result: the sign depends only on the sign selected at i. If a=−b, the other endpoint j controls it. This property is independent of which of the two pairs is listed first. Draw an arrow from the controlling pair toward the other. **The folded object is literally a tournament on floor(n/2) pairs**, with one extra polarity bit on each arrow and one mate bit per pair. At odd order it also has one center comparison bit per pair. Relabeling the two vertices inside a pair toggles its relevant polarity bits; the controller orientation itself stays fixed.

## Exact reconstruction and path rule

These data reconstruct every original comparison, and every assignment gives an α-symmetric board. Before fixing the spine there are k² bits for n=2k and k²+k for n=2k+1. Fixing the first half of the spine and its terminal comparison costs exactly k independent bits in either case. The free dimensions are k²−k and k², precisely Ω.

For a candidate order of the k pairs on the first half of a mirrored path, each consecutive comparison requests exactly one sign at its controller. The central seam requests one sign at the last pair: which vertex wins its mate comparison at even order, or which vertex points toward the fixed center at odd order. If closure is prescribed, the first pair gets a second endpoint request via its mate comparison. Conflicting requests reject the order, otherwise it has exactly 2^(k−r) lifts, where r is the number of pair variables requested. This finite rule distinguishes the influence of an arc from the polarity it carries; the unmarked quotient alone cannot count the blue paths.

## A blue metagraph move in this language

The move φ preserves the chosen spine and reverses the other comparisons. For consecutive pairs in the first half order, it keeps one of the two signs (a,b) and flips the other. Therefore it **reverses the controller arrow exactly on the k−1 links of the underlying half-spine**. At every other pair of pairs, it flips both a and b: the controller stays and the polarity reverses. On updated links the preserved comparison fixes the new controller's polarity. The central comparison is preserved; the other mate and (when present) center comparisons reverse except where used by the spine. Thus this is not an all-edge complement on the folded tournament. It is a specific path reversal of the controller field coupled to a polarity rewrite.

The identity was also evaluated on all symmetric tilings through n=9 (2, 4, 16, 64, 512, 4096, 65536 boards by order); the two-sign matrix proves it at every order. This gives a direct route to the blue connectivity question: study the signed controller path moves, rather than count all tournament labelings again. It does not assert connectivity.
