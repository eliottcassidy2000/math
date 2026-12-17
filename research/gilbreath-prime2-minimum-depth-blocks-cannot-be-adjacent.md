# At the minimum block count, free-turn blocks cannot be adjacent

Combine the [15,480-rank free-corner requirement](https://github.com/eliottcassidy2000/math/blob/6f2ccd0b00d684b9f41117a57ace82bb44f87108/research/gilbreath-prime2-one-ordinary-atom-per-even-toll.md) with the [physical age-block rank bound](https://github.com/eliottcassidy2000/math/blob/2d20a62cf80ec6ff74bdf0999b549af34dea90fd/research/gilbreath-prime2-free-turns-must-occupy-1311-depth-blocks.md). Work on the same candidate first-failure route, with the actual prime anchor and finite half-gap cap.

Use ordinary free-corner atoms, late cut QK−1=33,554,431, and Q=16,384. Let B count occupied residual degree blocks of width Q, X count those in which the high origin crosses a boundary, and G count adjacent pairs of occupied blocks **both** of which cross an origin boundary. Then
```
2B + X − G ≥ 5160.
```
In particular B≥1,720. At equality B=1,720, every occupied block crosses an origin boundary and **no two occupied blocks can be adjacent**. Their first-to-last span must cover at least 3,439 blocks, although only 1,720 are occupied. This is stronger than the separate occupied-block and address-capacity counts.

## Proof

Let m be turn age and c its ordinary atom origin in the common physical coordinate. The residual degree is m−1−QK before selecting either half of the ribbon. The important integer law is 0≤c(m')−c(m)≤m'−m, since the moving left endpoint changes by at most one per step. Each individual degree block therefore visits one or two consecutive high origins. If it visits one origin s, the two possible high factors are f(s,d), f(s,d−1), with f(s,j)(t)=binom(s,j−t) mod two. If it crosses from s to s+1, Pascal puts both pairs in the three-direction span of f(s,d), f(s,d−1), f(s,d−2). This holds across the even pure, mixed, and odd pure selectors, which use the same physical corner on two low halves and their XOR.

Now consider adjacent degree blocks d,d+1, both crossing. If the first crosses from s to s+1, the second must start at s+1 and cross to s+2. The only alternative would traverse at least three high-origin boundaries over these two blocks. The minimum integer travel from below the first boundary to at least the third is 2Q+1, but the first and last ages differ by at most 2Q−1. Thus the adjacent blocks share origin s+1. The two spans then share f(s+1,d): it is the top at the common origin in the first block and the bottom at that origin in the second. To count the saving rigorously even if cropping kills that vector, first use the formal Laurent series x^j(1+x^−1)^s, with all their integer exponents, and only then restrict to physical row indices. The common formal series is nonzero. Each such adjacent pair saves one dimension when its second block is added, since its first block was already included. Consequently the total high span has dimension at most 2B+X−G, and the sum of ranks in the three selectors is at most three times that.

The 15,480 requirement holds equally for the ordinary free-corner sum and its rational-packet form: they are exactly the same contribution before high projection and low filtering. Thus 2B+X−G≥15,480/3=5,160. At B=1,720 it forces X=B and G=0, giving the asserted spacing.

More generally, if S is the inclusive first-to-last span in blocks, the number of adjacent occupied pairs is at least 2B−S−1 (each hole separates at most one occupied run). At most 2(B−X) such pairs touch a noncrossing block, so G≥max(0,2X−S−1). This gives the additional necessary constraint S≥5159−2B+X. These are geometric restrictions on a hypothetical route, not an arithmetic exclusion on actual primes.
