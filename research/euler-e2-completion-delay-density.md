# The exact e=2 completion delay is read by congruence cylinders

For the already proved [e=2 first-complete rung formula](shannon-perfect-rotation-e2-first-complete-rung-exact.md), write the first complete rung as T+3+δ(T), p≥5. Equivalently δ(T) is max(0,j−(T mod 2^j)) over scales 1≤j≤floor(log₂ T), as in [Lagrange's equivalent formula](lagrange-e2-exact-first-complete-rung-binary-drain.md).

For k≥1 an exact alternate test is:
```
δ(T)≥k iff there is r≥0 with 2^(k+r)≤T and T≡r mod 2^(k+r).
```
Indeed if j−r≥k with r=T mod 2^j, reduce that equality to modulus 2^(k+r), which exceeds r. The converse uses j=k+r.

Consequently the set has natural density D_k, which is the measure of the union of the 2-adic cylinders r mod 2^(k+r) for r≥0. For justification truncate the union at r=R; every omitted cylinder has natural density 2^(−k−r), and up to X there are only O(log X) admissible r. Thus the total counting error from the integer endpoint effects is O(log X)/X in proportion, and the union bound on the tail is geometric. Finite initial exceptions to a fixed cylinder's height condition do not affect density.

The first 2^k cylinders are disjoint, since all require different residues modulo 2^k. The remaining union has measure at most the sum of its cylinder masses. This gives
```
2^(1−k)(1−2^(−2^k)) ≤ D_k ≤ 2^(1−k).
```
One can compute D_k to any requested precision with a finite disjoint-cylinder sieve: sort r in increasing order, accept it only if no previously accepted s satisfies r≡s mod 2^(k+s), and add 2^(−k−r). Such an earlier cylinder contains the new one; otherwise they are disjoint. Truncating after r=R incurs error ≤2^(−k−R). This separates the rare extremal clocks (powers of two) from the density of a prescribed post-centerless delay, without making any probabilistic assumption about the finite tower itself.
