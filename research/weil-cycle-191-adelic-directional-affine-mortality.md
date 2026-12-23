# Exact finite adelic box for placewise-directional rational affine mortality

2026-12-23 · cycle 72/223 · 000191. Read [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable/README.md), the projective rank-one seam and multi-prime valuation directions. Extend [integer expanding-affine reverse graph](https://github.com/eliottcassidy2000/math/blob/main/research/matrix-mortality-expanding-affine-exact-reverse-graph.md) to rational slopes of either common real direction, using forward bounds at some primes and backward bounds at others. This is a decidable restricted class, not general mortality or a Collatz proof.

Let a finite bank of invertible rational 2×2 matrices act in one specified rational projective chart as affine maps F_i(x)=a_i x+b_i, a_i≠0 rational. Add finitely many rank-one matrices with rational projective image and kernel. Assume:
1. At the real place either every |a_i|<1 or every |a_i|>1.
2. For every prime p, either every |a_i|_p≤1 or every |a_i|_p≥1. Different places may choose different directions; equality allowed at finite places.

Then mortality is decidable by a finite graph, with explicit witness length bound. This includes rational contractions such as slopes 2/3,4/9, for which neither the forward nor reverse integer-lattice argument applies.

## Proof
A zero product requires two rank-one letters separated by a word solely of invertible letters, with the intermediate projective map taking the earlier rank-one image exactly to the later rank-one kernel. Indeed all nonsingular products are invertible and every successful multiplication of a nonzero rank-one product by another rank-one map either preserves rank one or gives zero; at the first zero the last two rank-one letters must match their marked lines via the intervening invertibles. Conversely such a match makes a zero product. Infinity is fixed by the affine maps and cannot meet a distinct finite endpoint. It thus suffices to decide each finite x→y reachability instance.

For every prime p set C_p=max(1,|x|_p,|y|_p,max_i|b_i|_p), a nonnegative integral power p^e_p. Almost all C_p=1. If all slopes have |a_i|_p≤1, then whenever |z|_p≤C_p, every successor |a_i z+b_i|_p≤C_p by ultrametric inequality. Bound the entire successful orbit from x forwards. If all |a_i|_p≥1, then every predecessor |(z−b_i)/a_i|_p≤C_p, so bound the successful orbit backwards from y. In either case every intermediate lies in that same p-adic ball. Therefore its reduced denominator divides D=∏p^e_p, a single computable finite integer.

At the real place choose
R=max(|x|,|y|,max_i |b_i|/(1−|a_i|)) for all contractions,
R=max(|x|,|y|,max_i |b_i|/(|a_i|−1)) for all expansions.
Forward respectively backward triangle inequality bounds the entire successful path by |z|≤R. Consequently ALL successful paths lie in the finite set (1/D)Z ∩ [−R,R], with at most 2 floor(DR)+1 points. Build the directed graph on this grid containing an edge z→F_i(z) iff its endpoint is also in the grid (exact rational equality). Reachability in the original problem iff reachability in the graph, because the graph is composed of actual buttons and no true witness can leave this box. A shortest successful intermediate word has at most 2 floor(DR) letters, deleting repeated vertices. Adding two rank-one letters gives the full zero-word bound for that pair. The infinity and immediate zero/singular cases can be checked separately.

This is placewise, not a demand that every place expand simultaneously. The product formula permits opposite real/p-adic directions, and indeed those are useful here. Real direction is the unresolved condition for the two unguarded signed Collatz letters x/2, (3x±1)/2: both expand 2-adically, all other finite places give compatible directions, but their real slopes lie on opposite sides of one. Thus no finite archimedean box follows for unrestricted Collatz, even though the p-adic part is exact. Fixed banks of block-affine words all sharing a strict real slope direction do admit the box, provided their finite-place signs remain compatible. This does not assert every orbit eventually obeys such a bank.

Replay examples by integer addresses Dx:
- (2x+1)/3 and (4x−1)/9, source 0 target5/9: D=9,R=1, 19 candidate grid addresses; reachable subset {0,3,−1,5} and shortest hit length2.
- (3x+1)/2 and (9x−1)/4, source1 target2: D=4, R≤3 gives 25 candidate addresses; reachable {4,8} in that conservative box, hit length1.
- (−2x+2)/3 and (4x+1)/9, source0 target2/3: D=9,R=2, 37 addresses, reachable {0,6,1,2}, hit length1. All directed edges computed by integral numerator divisibility with the reported D.

## Fresh archival roots
- [Expanding affine mortality reverse graph](https://github.com/eliottcassidy2000/math/blob/main/research/matrix-mortality-expanding-affine-exact-reverse-graph.md): its integer-lattice plus monotone real bound is the one-shore special case, here replaced by the intersection of forward/backward local boxes.
- [Erdős prime-direction valuation tie fence](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-crypto-cycle-000191-prime-valuation-tie-length-fence.md): signed sums are protected by one valuation with a unique leading post. Here each finite place bounds ORBIT points from one selected end, not a cancellation criterion.
- [Gilbreath quartic dyadic fence](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-quartic-opposite-stencil-dyadic-fence.md): residue constraints restrict dyadic boundary data; our denominator bound is exact for every path in a directional affine chart and does not imply the needed Gilbreath size bound.
- [Cauchy's signed Collatz local mortality](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-ordered-009-crypto191-collatz-local-mortality.md) has true guarded reachability but all finite-modular tests accept. Our finite graph retains actual rational values rather than residue classes, and requires the extra common real direction that the full Collatz bank lacks.

No general matrix semigroup theorem, unrestricted Collatz, or planar-Jacobian result is asserted.
