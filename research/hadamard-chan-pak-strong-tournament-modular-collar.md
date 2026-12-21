# A one-arc strongly connected collar with exact modular control

For a tournament T write h(T) for its Hamiltonian path count, h(empty)=1, and
P2(T)=sum over S⊆V(T) of h(T[S])h(T[V−S]). This counts ordered pairs of paths with disjoint vertex sets covering T; empty paths are allowed. Both h and P2 are multiplicative under ordered sums of tournaments: split each ordered path or each of its two colors into its intersections with the ordered blocks, and concatenate in block order.

Put a source s and a sink t around a nonempty T, and reverse just s→t, so the edge is t→s. The resulting tournament C(T) is strongly connected, with directed diameter at most 3. Paths not traversing the seam t→s must start at s and end at t, contributing h(T). The paths using that seam split uniquely as (a path on S),t,s,(a path on V−S), contributing P2(T). Hence
h(C(T)) = h(T)+P2(T).

## A strong family with one hard output bit

Use the ordered bank of m two-party triangles from [the original communication construction](hadamard-tournament-seam-mod4-communication.md).
For a transitive triangle h=1 and P2=8. For a directed triangle h=3 and P2=12 (the six nonempty proper subsets contribute one each and the other two contribute three each). Writing k for the number of jointly active positions, the new strongly connected path count is exactly
h(C(T)) = 3^k + 8^(m−k)12^k.
The correction has exact 2-adic valuation 3m−k, hence vanishes modulo 2^(2m). In particular the same low output bit, (h(C(T))−1)/2 mod 2, is the same binary inner product. The earlier deterministic and randomized communication lower bounds therefore hold on strongly connected tournaments of diameter at most 3 with 3m+2 vertices. Neither party has to send anything to install the seam: it is fixed publicly. Checked all 84 pairs of inputs for m=1,2,3 by an independent vertex-subset Hamiltonian-path DP on the full collared tournament.

## Universal and amortized padding

For arbitrary T, place d transitive singleton blocks before it inside the collar. They preserve h and multiply P2 by 2^d. Thus any tournament has a strongly connected representative with the same h mod 2^d after adding at most d+2 vertices.

For preservation up to a known odd unit, the following six-vertex block B buys eight bits per copy, rather than one per vertex. Vertices 0 through 5 have outgoing bitmasks [40,1,3,6,15,30] in decimal, where bit j names vertex j. A subset DP gives h(B)=19 and P2(B)=256. For r copies of B followed by T, h(C(B^r→T)) ≡19^r h(T) mod 2^(8r). The known unit can be divided out. Exhaustive labeled enumeration through six vertices gave maximal v2(P2) of 1,2,3,5,6,8 at orders 1–6, respectively. No claim of optimal amortized rate at larger orders.

This collar preserves coarse count information and exposes its exact first correction. It does not preserve the count itself and does not fill a Chan–Pak gap. Its role is to check whether hard distributed information was an artifact of an ordered, disconnected-in-the-directed-sense construction.
