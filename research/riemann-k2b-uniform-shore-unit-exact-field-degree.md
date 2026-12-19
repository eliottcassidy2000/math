# K_(2,b): uniform large-shore unit charges force exactly degree b+1

Let b≥5. In K_(2,b), require that all b vertices in the large shore have charges equal to a common unit times a sign, signs chosen arbitrarily. The minimum number-field degree of a balanced column with all bond sums units is exactly b+1. There is an optimal witness positive on every root-free bond at one chosen real place. This is an exact cost of *uniformity on the large shore*, not a general lower bound for nonuniform columns.

## Proof

Divide by the common unit. The large-shore charges become some +1 and −1, and one small-shore charge is an algebraic integer α. For any subset S of the large shore, put S with that small vertex and its complement with the other small vertex. Both shores are connected, even if S is empty or full. The subset sums of the signed ones are every integer in an interval [−b_−,b_+] of length b+1. Therefore α+k must be a unit for every k in that interval.

Write f for the monic minimal polynomial of α. Since Norm(α+k)=±f(−k), the integer polynomial f has values in {−1,1} at b+1 consecutive integers. For two of those inputs at distance ≥3, the polynomial's value difference is divisible by the distance, hence zero. The graph on six consecutive integers with edges at distance ≥3 is connected: on {0,...,5} the edges 0–3, 0–4, 0–5, 1–4, 2–5 already connect it. Every further integer attaches back to the initial six. Thus all b+1 values are one common sign. The polynomial f minus that sign has degree deg f and at least b+1 roots, proving the lower bound.

For the witness take all large-shore charges +1 and the two small-shore charges α and −b−α. Choose the positive real root of
```
   α(α+1)⋯(α+b) − 1 = 0 .
```
This exists by monotonicity on the positive ray. Every factor α+k is an algebraic integer and their product is 1, so every one is a unit. The previous degree bound shows this polynomial is itself irreducible. A bond not splitting the small shore is detected by a singleton large-shore charge. Mark the second small vertex as root; all remaining root-free bond sums are 1 or α+k with k≥0 and are positive.

This gives a minimal-degree specialization of the degree-one primitive polynomial chart in this restricted family. At the [local binary level](https://github.com/eliottcassidy2000/math/blob/ea2cef0a484d1ff6a278456518fc84cbffd27649/research/gauss-complete-bipartite-bond-residue-dimension.md) the budget is just two coordinates. The gap is caused by a consecutive bank of integer translates, rather than a large orbit in any one residue field. Compare the [primitive coefficient CRT](https://github.com/eliottcassidy2000/math/blob/678dbdbaeefa8d63db427d135729f46bbf31b9be/research/riemann-graphic-charge-local-global-primitive-polynomial-crt.md) and the [fixed algebraic specialization](https://github.com/eliottcassidy2000/math/blob/db169afdc7be1ff5d273d3f706ef6c4869ea673c/research/integral-bond-charges-single-algebraic-specialization.md). No common Frobenius lift is asserted.
