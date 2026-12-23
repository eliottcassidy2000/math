# The two-sheet Farey clock for positive unimodular semigroups with rank-one seams

2026-12-23. Rotation 191, independent elementary matrix geometry from the rank-one line interpretation of matrix mortality. No general mortality or undecidability claim.

Let a finite set of nonzero rational 2x2 matrices consist of nonnegative integral matrices of determinant ±1, and rank-one matrices whose image and kernel each have a strictly positive rational slope. Then existence of a zero product has a finite exact two-sheet address test. The product length is measured in the supplied physical matrices, not in the number of elementary factors.

## Positive determinant addresses

Put L=[[1,1],[0,1]], R=[[1,0],[1,1]]; on a positive primitive column (u,v) they add one coordinate to the other. Every positive primitive pair is reached from (1,1) by a unique chronological word in L,R: subtract the smaller coordinate from the larger until the coordinates are equal (then primitivity forces 1,1), and reverse the history. Denote this word A(u,v). Thus each edge appends one named letter and increases height u+v strictly. Different words never represent the same rational slope.

Every nonnegative integral determinant-one matrix has a unique L,R factorization. Except for I its two rows are comparable componentwise. To see this in the only possible incomparable determinant-positive case, write a>c,b<d; then ad-bc=a(d-b)+b(a-c)>=a+b. Equality at 1 forces a=d=1,b=c=0. The reverse strict inequalities give negative determinant. For comparable rows subtract the smaller from the larger, removing the unique possible left factor L or R and decreasing total entries, until I. This proves existence and uniqueness. The factorization's chronological order is the reverse of the left-factor peeling order.

Let J=[[0,1],[1,0]]. For a determinant-minus-one nonnegative integral matrix M, M J has determinant one. Thus uniquely write M=B J^epsilon, epsilon=0 or1 and B a nonnegative determinant-one matrix. It acts on the Stern–Brocot address by
s -> (s if epsilon=0, complement(s) if epsilon=1) concatenated with w_B,
where complement swaps L and R (J fixes root and conjugates L to R). In particular address length cannot decrease, though the initial word's orientation may globally reverse. This is an exact positive integer lift, not just equality modulo a local denominator.

## Finite two-sheet reverse graph
Given positive source and target slopes with addresses s,t, the ancestor candidates of t under ANY inverse word in the supplied invertible matrices lie in
{prefix_j(t), complement(prefix_j(t)): 0<=j<=|t|}.
Indeed if a generator has appended word w_B, a reverse step requires that the current address end in w_B, removes that suffix, and complements the remaining prefix iff epsilon=1. This preserves the two-sheet set exactly. Discard lengths smaller than |s|. Construct the finite directed reverse graph by these named steps; shortest directed path from t to s gives exactly the least number of supplied invertible matrices carrying source line to target line, with the convention that t=s costs zero. Its state count is at most 2(|t|-|s|+1), and if reachable a shortest path is bounded by this number minus one. Paths of minimum length can be counted by the usual layered shortest-path recurrence, retaining generator identities if multiple generators give the same transition. This is a description of a special positive family, not a bound in the binary bit lengths of unrestricted rational inputs.

If all matrices have determinant one, the reflected sheet is unnecessary and the target's positive address difference is just a concatenation of the allowed words. For generators L^a and R^b, each consecutive run must be broken into allowed powers of its own letter; the exact shortest length is sum of the individual run-length coin costs. Mixed supplied words instead keep the full marked suffix.

## Rank-one products
Write each rank-one gate as u_i w_i^T, with positive projective image [u_i] and positive kernel line ker(w_i^T). A zero product is impossible with fewer than two such gates (invertibles preserve rank). In a product with several rank-one gates, collapse at each consecutive gate pair: G_j B G_i = (w_j^T B u_i) u_j w_i^T for the invertible intervening word B. The whole product vanishes iff at least one such scalar is zero. Therefore a shortest zero product has exactly two rank-one gates, with only invertibles between them, and its exact length equals
2 + min_{i,j} dist(image G_i, kernel G_j)
using the reverse graph above (infinite if every distance is infinite).
A zero generator, if allowed separately, has length1. The theorem does not cover arbitrary signed invertible matrices or rank-one gates with nonpositive image/kernel. These conditions, not the dimensionality alone, make the finite address test possible.

Verification: for dictionary (L,RR,LR with prior reflection,J,RLL), directly enumerated forward reachable address states up to length8 from all 15 addresses of length<=3, and independently used the two-sheet reverse graph for every target of length<=8. All 7,665 reachability and shortest length comparisons agree (including zero-cost source=target and zero-length J reflection).

## Connections
- Prior marked Collatz signed table overlap and finite route limits: https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-signed-table-arcs-centered-overlap-and-finite-route-limits.md — here a positive height gives a genuine finite target reverse clock; Collatz does not inherit that bound.
- Prior Farey exact height lift: https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-farey-arc-harmonic-height-lift-budget.md — projective rational equality and the physical primitive integral pair are kept simultaneously.
- Prior finite BS23 ordinary Aut rung: https://github.com/eliottcassidy2000/math/commit/09de91a7e47dbb961b1327f9cea9f2c66af863b6 — the two sheets code an actual reflection rather than arbitrary extra central directions.
- Shannon's partial-permutation exact common register: https://github.com/eliottcassidy2000/math/commit/316c6af10d061fe3debcf3d9ed2eceecf6a02f1c — here the two-sheet prefix is the exact shared read, not merely a length bound.
- Prior signed graph loop expansion: https://github.com/eliottcassidy2000/math/commit/2b3fc70a3fbdb8a3eac0a7138938e69766a1c75f — reflected signs must travel on the same named path.

No claim about arbitrary 2x2 mortality, halting, or Collatz.
