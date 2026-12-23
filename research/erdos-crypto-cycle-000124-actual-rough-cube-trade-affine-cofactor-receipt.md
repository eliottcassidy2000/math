# 000124 — independent actual rough cube trade and centered four-pair cofactor receipt

Cycle 191/223. Independent physical number theory. Parmenides has concurrently found an actual rough cube board. This is a separate exact construction with factors near 10¹², plus the affine cofactor relation and a centered four-pair identity. It is not a prime-free interval.

## Twelve distinct prime labels
In the off-diagonal 4×4 board, use entries 10¹² plus the following signed offsets (diagonal absent):
—  -867  -483  841
921  —  -1469  39
-707  1587  —  -1389
-723  -1229  1443  —

Each of the four row and four column offset sums is −509. To find it, sieve offsets −1999,…,1999 odd by all primes through 1000001, retaining 149 certified primes. Sample six distinct candidate offsets a,b,d,e,g,h; put S=(a+b+d+e+g+h)/2 and derive c=S−a−b, f=S−d−e, i=S−g−h, j=S−d−g, k=S−a−h, l=S−b−e. This fills rows [−,a,b,c],[d,−,e,f],[g,h,−,i],[j,k,l,−]. All six derived offsets must be in the certified set; enforce twelve distinct labels and eight distinct triprime products. This is a finite additive-semimagic search, not trialling arbitrary enormous product lists. The recorded board was reached by a deterministic xorshift stream after 3,895,812 iterations (seed 987654321). Trial division suffices for primality since every square root is <1000001.

The four row products:
999999999490999999283411000352178001
999999999490999998625678999947234989
999999999490999997655671001558470501
999999999490999998071831001282202181

The four column products:
999999999490999999194131000470779281
999999999490999997739191001691016741
999999999490999997892791001023847461
999999999490999998810478999954442189

All eight are distinct, the total products agree by construction, and exact arithmetic verifies equal additive sums. With integer anchor P=999999999490999997655671001558470500, width between extreme products is 1627739998793707500, about 1.627739999√P. The largest offset above P is 1627739998793707501, whose square is less than 4P (direct integer check), so the entire example lies strictly in (P,(√P+1)²). All factors exceed 9.99·10¹¹, whereas P^(1/4)√log P<10¹⁰ since P<10³⁶. The anchor is not certified prime.

## The affine cofactor layer
Let α=E₂(column)−E₂(row) and β=−(E₃(column)−E₃(row)). Equal sums and products give P_C(z)−P_R(z)=αz²+βz. Independently verifying Neményi's concurrent formula, set d_ij=(r_i−c_j)/q_ij when i≠j, d_ii=r_i−c_i. Then
∏_j d_ij=α r_i+β,  ∏_i d_ij=−α c_j−β.
Write R_i and C_i for products omitting diagonal in row and column. Dividing by the same diagonal difference and adding proves R_i+C_i=α. Moreover β=−c_i R_i−r_i C_i, and ∏R_i=∏C_i because both multiply the same twelve cofactors. q_ij∤β since q_ij divides r_i but not c_i nor any of the small factors of R_i. This uses physical incidence, not an arbitrary solution to the complementary equations.

New centered four-pair identity: Z_i=2R_i−α=R_i−C_i gives
α² Σ_i Z_i + Σ_(i<j<k) Z_i Z_j Z_k=0
whenever α≠0, by comparing ∏(α+Z_i) and ∏(α−Z_i). In contrast to the 3×3 magic cofactors, this is a four-port cubic constraint of complementary shores, with no fourth-order term. If α=0 the product relation is automatic for four shores; the physical β and difference identities remain.

For our board the exact values are
α=34088169461068800
β=-34088169443717921629217330887189849630557175048012800
R=(1015585156578484800, 76989832804684800, -148383796477593600, -66839547962880000)
C=(-981496987117416000, -42901663343616000, 182471965938662400, 100927717423948800)
Every displayed pair sums to α and the products agree exactly; gcd(β, product of all twelve distinct primes)=1. The off-diagonal signed cofactors and diagonal differences are
89279999881398720  1544220  1390620  472932
-568452  886487998256218248  732888  -184800
-1538460  -83520  -237119999465376960  -1154808
-1122300  332640  179040  -738647998672240008
The twelve off-diagonal values are all of magnitude <1.6·10⁶, much smaller than the prime guards; the four diagonal values are large. Their separate physical meanings must not be conflated.

## Fresh roots
* [Cube unitary clock packet](../05-knowledge/results/cube_unitary_clock_packets_20261018n.md): exactly K4,4 minus a matching and twelve named supports. This is the same graph, with actual prime weights and a separate cofactor read.
* [Magic-square diagonal repair lattice](./magic-square-five-variance-and-diagonal-repair-lattice.md): removing the diagonal creates genuine new constraints rather than erasing it from the inverse register.
* [Affine owner-boundary cross-resultant THM3038](../01-canon/theorems/THM-3038-split-monogenic-order-cross-resultant-conductor-and-affine-owner-boundary.md): retain polynomial difference and explicit resultant-derived divisibility as an integral feasibility condition.
* Parmenides's independent actual cube witness and Neményi's complementary cofactor law are concurrent confirmations. The present example and centered cubic identity give a second physical control; neither implies a supposed Andrica-failed interval exists.
