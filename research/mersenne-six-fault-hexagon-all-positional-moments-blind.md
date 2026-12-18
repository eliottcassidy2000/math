# Six-edge hexagons that no unweighted positional moment can see

On an odd Mersenne clock with m≥5, N=2^m−1, take distinct positive step lengths A,B,C from the binary layers. Form the cycle with successive directed steps
```
+A, −B, +C, −A, +B, −C.
```
Use the direction signs as the signed pair faults, or negate them all. The resulting hexagon is simple: its relative vertices are 0,A,A−B,A−B+C,C−B,C; coincidences would force equal powers or one power equal to the sum of two distinct powers, also impossible modulo N because all the relevant differences have magnitude less than N.

**Every** unweighted positional check Σ f(x)·fault(x,i), with arbitrary f and x the positive-edge start, vanishes. The three positive starts are exactly the three negative starts as a multiset. Endpoint XOR, total signed weight, and indeed all functions of the layer alone also vanish. This is strictly stronger than simultaneous failure of first and second moments.

For each unordered triple of layers there are exactly 2N distinct signed examples of this displayed family. Fix A, choose the other order and the physical start, and use traversal signs. From the signed pattern, start at its positive-fault A-edge and take the traversal in which the fault signs agree with the directions of the steps; this representation is unique. Reversing the traversal is already included by changing the order and the start; a separate global-sign choice would double count. In particular the 31-clock has 620 such patterns. See also [Littlewood's completeness proof](./littlewood-mersenne-six-fault-balanced-marginals-exact-classification.md).

## The first mixed read in the power-moment dictionary

The weighted linear start read `Σ length·x·fault` still vanishes. But with the square of the length, the exact reading is, up to global sign,
```
Σ length²·x·fault = (A−B)(C−B)(C−A) mod N.
```
In a translated coordinate the positive and negative contributions in each layer cancel the added constant. The three paired starts are 0,A−B,C−B; the mixed reading factors by subtracting the weights paired at each start. If q is a prime divisor of N with ord_q(2)=m, the three lengths are distinct mod q, and none of the three differences vanishes. For example q=73 suffices at 511 sites and q=23 at 2,047 sites. For prime divisors of smaller order a repeated pair of layer residues makes this same test fail for a triple containing that pair.

Thus the first successful check in the family Σ length^k·x·fault has k=2 for these hexagons, over a prime divisor of full order. This is a specific six-edge obstruction and repair, not a claim that the additional read detects every six-edge pattern. The structural distinction is between separate marginals and their joint pairing.
