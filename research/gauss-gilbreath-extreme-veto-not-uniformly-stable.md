# The real-cap extremal veto is not uniformly stable in depth

[Shannon's full-cone certificate](https://github.com/eliottcassidy2000/math/blob/57541ac7215326b926a893e9b6622d48340fb0d0/research/shannon-gilbreath-cap-extreme-full-cone-certificate.md) forces every base entry to be extreme when a cone reaches the cap M exactly. For a *near*-cap cone, a fixed interior defect can remain even while the apex tends to M. In fact for every depth n≥3 and every b∈(0,M), put δ=b/(n−1) and start with
```
M, 0^(n−2), δ, b.
```
The base length is n+1, and the apex is **M−b/(n−1)**. In particular taking b=M/2 leaves a midpoint defect while the deficit shrinks exactly as M/[2(n−1)]. Any Lipschitz inverse bound taking the worst base distance from {0,M} divided by the apex deficit must have constant at least n−1 at depth n.

Proof: the left parent cone starts `M, 0^(n−2), δ`. Its first two endpoint impulses stay separate until the final comparison; its apex is M−δ. The right parent starts `0^(n−2), δ, b`. The single δ impulse immediately left of the final (rightmost) diagonal continues contributing δ at every level. Consequently the exterior diagonal follows `b, b−δ, …, b−(n−1)δ=0`. The two parent apices are therefore M−δ and 0. The final absolute difference is M−δ. For n=3 this gives (M,0,b/2,b); its rows make the construction visible without a large experiment.

More generally put any binary δ-tape between the left M and the right b. Until either exterior diagonal crosses δ, its loss is exactly δ times the number of ones on the adjacent binary Pascal edge of that tape. The displayed family chooses one tape whose two edge counts are 1 and n−1. This is why a local exact separator in the ternary model is fundamentally different from a depth-uniform approximate separator on a real-valued board.

Connections used: [the cap-two exact clock](https://github.com/eliottcassidy2000/math/blob/f781d731da23bfcda4aa3d020600940f7e75ed7f/research/gauss-gilbreath-cap-two-periodic-exact-extinction.md) distinguishes literal odd slices from approximate ones; [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) keep the outside diagonal; [rooted observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keep the fixed interior site named. These are synthetic cap boards, not a prime-gap counterexample.
