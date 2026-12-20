# A polynomial pulse budget for leftward Gilbreath cooling

[Riemann's propagation theorem](https://github.com/eliottcassidy2000/math/blob/06b7463d65a62ef5c2671e2a8330ad8ac430f776/research/riemann-gilbreath-leftward-stabilization-prime-parity.md) uses infinitely many binary ones at the right. A finite version can use a single pulse count, with a polynomial loss in the number of columns. This holds on any nonnegative integer absolute-difference array.

Write A_i(t+1)=|A_i(t)−A_{i+1}(t)|. Suppose the rightmost column A_s is binary at all integer times a,…,b, and at time a all k columns immediately to its left are ≤H, where H≥1 is an integer. Denote by P the number of ones of A_s on a≤t<b. Then all k left columns are binary by time b whenever

    P ≥ (H−1) Σ_{r=0}^{k−1} 2^{popcount(r)} + k(k−1)/2.

They stay binary for the rest of the same right-hand binary window. For k=2^h the sum is 3^h; for arbitrary k it is O(k^{log₂ 3}). This replaces a repeated factor-of-two pulse loss at each column by Pascal support at the actual distance.

**Proof.** The maximum of the k+1 columns never exceeds H on the window, since absolute difference does not exceed the larger operand. Proceed one column at a time. At the stage at distance r+1, let the previous column at distance r already be binary from time d onward. Modulo two,
    
    A_s(t) = Σ_{j=0}^r binom(r,j) A_{s−r}(t+j)   (mod 2).

At most 2^{popcount(r)} of those coefficients are odd, by expanding (1+X)^r in characteristic two by the binary digits of r. For any segment d≤t<e−r, summing the implication “a right-hand one needs at least one marked previous-column one” shows that the right-hand one count is at most 2^{popcount(r)} times the previous-column one count over d≤t<e. Give this stage the first segment with (H−1)2^{popcount(r)}+r right-hand ones. Dropping the last r time positions loses at most r of them. Thus the previous column supplies at least H−1 ones by time e. While the next left-hand value exceeds one each such one reduces it by one, and a zero leaves it unchanged; after hitting {0,1} it stays there. This closes the stage. The summed hypothesis guarantees the needed consecutive segments. If H=1 the conclusion already holds without any pulse budget.

The estimate only counts right-hand pulses during a *certified integer-binary* window. A parity-only window, a full Euler tour, or a finite census of separate binary readings does not supply that hypothesis. For actual prime half-gaps, this is therefore a finite transfer criterion and not a proof of Gilbreath. The right-hand parity sequence could be sparse; no assertion is made that a prime window provides the stated pulse budget.
