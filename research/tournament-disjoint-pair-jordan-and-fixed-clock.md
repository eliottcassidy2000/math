# The Jordan clock distinguishes equal-rank disjoint-pair reads

The [four-class rank pairing](https://github.com/eliottcassidy2000/math/blob/1d9c15ce3be6bfc0b6f39844a45d7958660bb4cd/research/hardy-tournament-disjoint-pair-four-class-rank-pairing.md) proves that the binary disjoint-pair operator A has A³=A and equal ranks at adjacent even and odd orders. The number of fixed points on its image distinguishes those equal-rank clocks.

For n≥3 set N=binom(n,2), K=BᵗB, J=11ᵗ, and A=I+K+J as in the rank pairing. On the recovered space im A, A is an involution. Put M=rank A and h=rank((A+I)|_(im A)). There are h two-dimensional Jordan blocks at eigenvalue 1, M−2h one-dimensional blocks at 1, and N−M one-dimensional blocks at 0. The exact h table is

| n mod 4 | h |
| --- | ---: |
| 0 | n−1 |
| 1 | 1 |
| 2 | n−2 |
| 3 | 0 |

For even n, B has image the even vertex subspace and ker Bᵗ is the line of constant vertices. That constant line belongs to the even subspace, so K has rank n−2. The all-edge vector is not a cut for n≥3: its restriction to a triangle has odd sum, whereas every cut has even sum there. The indicator of any one triangle is in ker B but has odd edge sum. Thus K and J have disjoint images, and a triangle can toggle J without affecting K. When n=0 mod 4 the entire space is recovered; h=rank(K+J)=n−1. When n=2 mod 4 the recovered space is the even edge subspace; J is zero there, but K still has its full image because the same triangle can adjust parity, giving h=n−2.

For odd n the recovered space is inside ker B. If n=1 mod 4 it is the entire cycle space and A+I restricts to the rank-one J; a triangle supplies the nonzero value. If n=3 mod 4 the recovered space already has even edge sum, so A+I is zero. Finally A³=A gives a direct sum of kernel and image, and on the image (A+I)²=0, proving the Jordan claims.

On im A the fixed count is 2^(M−h) and the number of nontrivial two-cycles is (2^M−2^(M−h))/2. The rank-six clocks at n=4 and 5 therefore have respectively eight and thirty-two fixed recovered masks, and twenty-eight and sixteen two-cycles. The common rank conceals a fourfold change in fixed count. These are clocks on named linear arc masks, not periods of relabeled tournaments.
