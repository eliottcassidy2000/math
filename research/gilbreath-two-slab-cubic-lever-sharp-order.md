# Two short repair slabs also gain at cubic order

Fix the two slab quotas and the combined first two binomial moments. On two length-L slabs whose starts are separated by D≥L, the possible variation of the third binomial moment has diameter O(L⁴+DL³). There are named quotas and lower moments giving a fully distinct physical progression of diameter Ω(DL³). An additional local bank of comparable length fills every residue of that progression whenever D≤cL⁴. Hence the separation gain survives while preserving **both** lower moments, not just the first. This extends the [quadratic two-slab lever](https://github.com/eliottcassidy2000/math/blob/9e2dad381f967ae969566844ec2ff62d37c0705f/research/gilbreath-two-slab-lever-exact-quadratic-moment-bank.md).

## Upper bound with no separate per-slab moment assumptions

Let a_j,b_j be the differences of the jth binomial moments between two configurations in their respective local slab coordinates. Fixed quotas give a₀=b₀=0. Translation by D and the fixed lower global moments give a₁+b₁=0 and a₂+b₂+D b₁=0. Therefore the actual cubic difference is
```
a₃+b₃+D b₂+binom(D,2)b₁
= a₃+b₃+(D+1)b₂/2−(D−1)a₂/2.
```
The local moments obey |a_j|,|b_j|=O(L^(j+1)), proving the bound. In particular the apparent D² term is not an independent benefit. For the residue ceiling, the same translate formula with integer moments shows the global cubic values modulo D/gcd(D,2) can occupy only a consecutive residue arc of length O(L⁴), because all nonlocal terms are multiples of that modulus. When D≫L⁴, no allocation in a fixed lower-moment fiber can give a contiguous interval longer than O(L⁴), even though the total diameter may keep growing.

## Physical lower bound, with fixed quotas

Take the [exact local quadratic bank](https://github.com/eliottcassidy2000/math/blob/9e2dad381f967ae969566844ec2ff62d37c0705f/research/gilbreath-two-slab-lever-exact-quadratic-moment-bank.md), a family of disjoint zero-count and zero-first-moment switches whose subset sums cover 0 through Θ(L³) in degree two. Use the same switched support in each slab, with opposite orientations. If the local switch polynomial is f(W), the paired polynomial is (Wᴰ−1)f(W). It preserves each slab count and first moment separately and cancels the combined second moment. Its cubic read is exactly D times the original quadratic read: in the coordinate v=W−1 the two leading terms are Dv and c v². All supports within each slab remain disjoint. The paired subset therefore covers D times every integer in a range of length Θ(L³).

To fill the pitch, append a separate cubic bank. A grade-three unit is available directly: let U be the grade-two unit exchanging {0,4,6} for {1,2,7}. Then
```
[(W^9−1)−W^18(W^8−1)]U
```
has four translated copies of U with starting sites 0,9,18,26, disjoint because U uses only 0,…,7. Its cubic coefficient is 9−8=1 and the earlier ones vanish. For a larger bank, initialize 4,096 such unit switches on disjoint blocks. At each dyadic scale s add s parallel translates of (W^s−1)(W^(2s)−1)(W^(4s)−1) in an 8s-slot block: every coin is 8s³, the s supports partition the block, and their total is 8s⁴. The initial units cover the coin sizes through s=8. For s≥16 the preceding single scale already contributes 8(s/2)^4≥8s³. Thus the subset sums stay contiguous and give capacity Θ(L⁴) in a bank of length O(L) at fixed grade. A local capacity ≥D−1 then fills the coarse pitch exactly, without slot reuse.

These are named repair banks for moment vectors. The construction does not solve fourth-moment compensation on the original prime tape.
