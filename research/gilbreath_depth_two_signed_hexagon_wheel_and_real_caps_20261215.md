# Sparse signed-hexagon inversion for depth-two Gilbreath screens

**Proved:** a wheel-aware path decoder of the exact depth-two raw signatures. **Finite-exact:** actual local caps below 100,000 with one prime-side constraint not contained in the centered forward masks. No claim for the anchored infinite wall.

[Forward saturation](https://github.com/eliottcassidy2000/math/commit/bbb5ac36afddbcc65c061127b056a599f83964df) says higher untrimmed centered masks on a fixed raw tape cannot reject a propagated cross. To use the raw tape's arithmetic instead, invert adjacent depth-two signatures *jointly*. This extends the [977/6977 raw-lift wheel example](https://github.com/eliottcassidy2000/math/commit/ad891bf8e7c3bf0e3cadebd7c0e7f53a0699090c), without enumerating all normalized raw gap words to decide feasibility of pinned seed values.

## A signature is a primitive hexagon

For raw half-gaps (a,b,c), write u=b−a and v=c−b. Keep the **raw** signature (G,R,e) consisting of gcd, span and normalized Pascal parity, not just the printed set of heights after clipping:
```
G = gcd(u,v),   R = max(|u|,|v|,|u+v|),   e ≡ (u+v)/G mod 2.
```
When G=0 the unique signed pair is (0,0). Otherwise H=R/G is a positive integer, and the possible (u/G,v/G) are primitive points on the boundary of the integer hexagon max(|x|,|y|,|x+y|)≤H with x+y of parity e. Each of the six half-open sides has exactly φ(H) primitive points by reducing to gcd(j,H)=1 for 1≤j≤H. This convention counts vertices correctly at H=1. The cyclic permutation of (x,y,−x−y) preserves the shell and primitiveness. Exactly two entries are odd, and the three possible positions of the even entry occur equally often. Hence **exactly 2φ(H) edges for e=0 and 4φ(H) for e=1**. Generate this sparse list by using one of the three saturated coordinates and scanning along the edge; not by testing a square of possible heights.

Consecutive triples share the **signed** difference v, so their lists are successive path layers. A transition (u,v) has depth-two height ||u|−|v||, letting pins or unary caps delete edges before propagation. Every path integrates to a raw gap word up to one additive constant. A path with height labels from a prescribed set at each site is a simultaneous raw-lift witness; separately feasible seed heights do not suffice.

## Attach the prime wheel without enumerating paths

Let W be an odd squarefree wheel. For p_j an odd prime label and g_j=(p_(j+1)−p_j)/2, the signed difference u_j=g_(j+1)−g_j has the recursion
```
p_(j+2) ≡ 2 p_(j+1) − p_j + 2 u_j   (mod W).
```
Keep the state (u_j,p_j mod W,p_(j+1) mod W), initially all allowed pairs of unit residues and all source differences from the first edge list. Walk the edge lists using the displayed recurrence, rejecting a nonunit new residue; after the last edge also check the label produced by the last signed difference. The path keeps the same two affine constants all the way through. Conversely an accepted state path integrates to an odd increasing **integer** tape avoiding the wheel: choose the first label and gap with the given residues (2 is invertible mod W) and add a sufficiently large common multiple of W to the gaps to make them positive. It does not prove primality or consecutiveness of that tape. Actual prime windows beginning above the wheel primes necessarily pass.

With E_j the number of shell edges, pinned feasibility uses at most W²ΣE_j residue transitions (plus linear-in-H edge generation) and rolling space. At every step the fold itself reads the same u_j on all uses; the wheel passes information in the opposite, raw-to-prime direction. Reverse all signed differences and negate both prime residues to get a symmetry, but do not quotient signs independently.

A speed rule comes from the [archived affine blocking/shear threshold](https://github.com/eliottcassidy2000/math/blob/3b97e015e0cc52f235f3c67c9b4807acf3ca46e1/research/ramanujan_gilbreath_wheel_shear_affine_blocking_threshold_20261214.md), based on [Brouwer–Schrijver](https://ir.cwi.nl/pub/9858/9858D.pdf). For a fixed signed word with free initial label and gap, modulus q cannot exclude any tape with fewer than 2q−1 labels. The possible initial residues for different odd primes combine independently by CRT, so such a q can be skipped even after applying smaller wheels. Thus mod 3 is the only possible sieve at seven labels; mod 5 can first help at nine. Do not prune q via this rule if either affine starting residue is already pinned or otherwise constrained at q.

## Actual local cap, and where mod 5 first helped in this scan

On consecutive primes **103,107,109,113,127,131,137**, the four signatures are (1,1,0),(1,6,0),(5,5,0),(1,5,0). Up to global negation, the entire signed paths are (1,−1,−5,5,−3) and (1,−1,−5,5,−1). They yield apex heights 2 and 0 respectively. For the first, each possible starting gap modulo 3 makes the labels (normalized to start at 0) cover all three residues. The second has a choice omitting a residue. Hence only 0 remains in the genuine-prime candidate set. No repeated forward centered screen could give this inference.

The [exact finite replay](../04-computation/gilbreath_depth_two_signed_hexagon_wheel_20261215.js) counts terminal height sets by enumerating signed paths because the target is a nonlinear apex, rather than testing one prescribed seed. It reports:
- Seven prime labels: 9,583 consecutive windows above 5, 1,554 smaller apex sets after mod 3, and 368 windows newly certified at most 1 by mod 3.
- Nine prime labels: 9,581 windows, 1,726 smaller sets and 569 new cap-one certificates after mod 3. Mod 5 strictly shrinks one more: at **74017–74099** it removes height 1, leaving the actual apex 3. This shows mod 5 improves exactness but need not improve a safety cap.
- At 389 the exact **raw** depth-two signatures admit (0,1,1,0) and (0,1,3,0) before arithmetic, and only (0,1,3,0) after mod 3. The clipped or displayed masks are weaker: [all four histories can occur with that weaker signature](https://github.com/eliottcassidy2000/math/commit/eac4ff3a184f69dc00ea6564afed3c8833184a9b). At 977 and 6977 the exact raw signatures are already different, while the displayed screen signatures agree. Do not identify these two observation models.

**Next proof obligation.** To reach the wall, replace the short depth-two path description by a low-cost read of raw gaps beneath a certified deeper cap, and test if the wheel then forces a nonextreme height in the boundary cone. These cap-one witnesses are interior, not a proof by covering all wall indices.
