# Lap 107: spectral square-root Helly bound for genuine quadratic wheel slices

Cursor 000046; operational material excluded. Independent finite-field geometry. Roots: [CRT fixed-root Hamming Helly](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-hamming-slice-raises-helly-order.md), [root-bank ternary nerve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-root-bank-nerve-ternary-circle-and-helly.md), [Berggren parent and Petersen five charts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-parent-tetrahedron-petersen-five-charts.md).

Among genuine quadratic slices over F_p (no constant or linear slices), the maximum size of a minimal empty intersection of their omitted sets is at most
   floor((3+sqrt(4p−7))/2).
This strengthens the elementary (p+1)/2 bound of lap106 for large p. It is a square-root bound independent of number of slices and valid for both Paley orientations.

Proof: write each omitted half-set S_i={x:χ(x−u_i)=−ε_i}, ε_i=±1. For an inclusion-minimal empty family of size s, choose a private witness x_i in all other S_j but not S_i. Witnesses x_i are distinct. If s≥3, centers u_i are distinct too: identical center and sign gives duplicate set, while identical center and opposite sign is itself a two-set empty intersection. Let Q_(u,x)=χ(x−u), and let z indicate the s private witnesses. Then at row u_i the off-diagonal s−1 terms all equal −ε_i, and the one remaining term is ε_i or 0, giving |(Qz)_(u_i)|≥s−2. Since Q^TQ=pI−J (quadratic character sum evaluates off-diagonal inner product to −1), the sum over all rows is ||Qz||²=ps−s². Consequently s(s−2)²≤ps−s², equivalent to s²−3s+4≤p, proving the bound. s=2 case always obeys it. This is a physical joint witness method, not a count of individual quadratic images.

Finite exact census of all 2p possible omitted half-sets, using minimal-empty-family DFS, gives:
|p|exact max s|square-root upper|one witness (center, leading squareclass representative)|
|--:|--:|--:|--|
|3|2|2|(0,1) (1,1)|
|5|3|3|(0,1) (1,1) (3,2)|
|7|3|3|(0,1) (1,1) (2,1)|
|11|4|4|(0,1) (1,1) (2,1) (6,2)|
|13|4|4|(0,1) (1,1) (3,1) (4,1)|
|17|5|5|(0,1) (1,1) (4,1) (5,1) (11,3)|
|19|5|5|(0,1) (1,1) (2,1) (4,1) (11,2)|
|23|5|6|(0,1) (1,1) (2,1) (3,1) (6,1)|
|29|6|6|(0,1) (1,1) (3,1) (4,1) (16,2) (17,2)|
|31|6|6|(0,1) (1,1) (2,1) (11,1) (3,3) (8,3)|
The bound is equal to the true maximum for every listed p except p=23 (upper6, actual5). Replay method: build all masks S; begin current intersection I=whole field, no private masks. When adding a new set B, its private mask is I\B (must be nonempty); intersect each old private mask with B (all must remain nonempty). Recurse with I←I∩B and sets in fixed increasing index order; I empty is a valid minimal family. Prune if number chosen + |I|≤current best since each additional essential set removes at least one remaining point. This is exhaustive by monotonicity of private witnesses in any minimal family. Node counts were 3:11, 5:21, 7:126, 11:447, 13:1985, 17:4626, 19:11202, 23:51791, 29:137526, 31:238505.

For p3/p5 the exact 2→3 transition persists. At p7 the Fano-style same-sign triples already cap witnesses at three; spectral data recover that and all tight small cases above. Every such half-set family can be realized as slices of one degree<3p integer-valued polynomial by triangular coefficient gluing (lap106), so these are actual finite wheel witness sizes. Adding constant slices can invalidate this stronger bound because a constant slice omits p−1 values, and one quadratic plus its missing singleton-removing constant slices can need (p+1)/2 tests. Thus the named type must be retained. The square-root extremal geometry complements Euclid's local cyclic-triangle holonomy and Shannon's weighted cut budgets, without claiming a full prime-gap or Moore graph proof.
