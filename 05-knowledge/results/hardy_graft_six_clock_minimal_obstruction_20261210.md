# An irreducible six-clock obstruction in the fixed S225 graft

Euclid [found the excluded cylinder](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796943427591199) for the seed x=(5,1,7,1). This note independently replays it and strengthens it: **dropping any one of its six modular requirements makes it attainable**. In particular, every five-clock compatibility test on this instance passes, yet the whole join fails.

For the fixed [four-vertex graft](session225_graft_recovery_20261108/PROOF.md), write h(j) for the first coordinate of K^j x, with
```
K = [[5,-5,27,-22], [1,-1,6,-6], [5,-4,29,-20], [1,-1,7,-6]].
```
In clock order (32,9,7,5,53,29), the target vector is (7,0,3,2,2,22).

## Exact finite interface

The eventual orbit periods of the full state modulo the six moduli are, respectively, 16, 78, 42, 5, 148876, 707280. Only the dyadic clock has a transient: j=0, which misses h=7 mod 32. These data are simply orbit repetitions, not claims about an asymptotic series.

Let P_i be the state period and R_i the residues of j for which the target is read. Set L=21840. This L contains every pairwise gcd(P_i,P_k). Define d_i=gcd(P_i,L) and S_i as the projection of R_i mod d_i. A simultaneous positive depth exists if and only if some a mod L satisfies a mod d_i in S_i for all i. Necessity is immediate. For sufficiency, choose any local lift r_i in R_i above a. These lifts agree with each other modulo gcd(P_i,P_k) since that gcd divides L, and with a modulo gcd(P_i,L). The generalized CRT gives an unrestricted progression of positive depths. No regular-phase restriction is used.

The six d_i are (16,78,42,5,364,1680), and the six projected set sizes are (1,6,6,1,363,1665). Imposing just the 32, 9, 7 and 5 clocks leaves a=6131,11811,14851 mod 21840. Adding the 53-clock keeps exactly the first two; adding the 29-clock keeps exactly the last. This proves impossibility.

## Positive depth witnesses for all proper subsets

Each row drops one clock. Fast modular exponentiation verifies the displayed vector, in the original clock order.

| Clock dropped | Depth j | All six readouts |
|---|---:|---|
| 32 | 2841165826 | (25,0,3,2,2,22) |
| 9 | 2931082291 | (7,6,3,2,2,22) |
| 7 | 1015038211 | (7,0,0,2,2,22) |
| 5 | 2113371203 | (7,0,3,1,2,22) |
| 53 | 6479491 | (7,0,3,2,41,22) |
| 29 | 3500531 | (7,0,3,2,2,11) |

## Small replay

For each m, start with x mod m and apply y → Ky mod m until a state repeats. If its first index is μ and its current index is j, use P=j−μ and
```
S = { t mod gcd(P,L) : μ <= t < j and orbit[t][0] == target[m] }
```
Check all 21840 interface addresses. For the table use ordinary square-and-multiply on K modulo each m; no iteration to the billion-scale depths is needed.

## Frontier

The obstruction is specific to one seed and one prescribed cylinder. It is not an obstruction for every seed, for readouts after shortcut Collatz, or to appending 29 by changing the seed menu. Next, search for a second seed that fills the excluded cylinder and ask whether a small menu covers the whole bank. Keep the complete projected relations in that search: local surjectivity and even every five-clock projection miss this obstruction.
