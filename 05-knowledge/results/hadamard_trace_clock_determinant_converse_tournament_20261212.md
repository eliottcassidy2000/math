# Determinant-controlled converse saves every independent pair in dimension two

The [unmarked affine group](./hadamard_bose_chowla_unmarked_affine_plane_automorphisms_20261212.md) recovered from the trace clock cannot act exactly on a tournament of point labels. But allowing converse according to *which* semilinear comparison was applied changes the error scale, and detects a real dimension-two exception.

Let V=F_q^n, q odd, and put a tournament on V\{0}. For g=(A,F) in ΓL(n,q), transport the tournament and also take its global converse iff det A is a nonsquare. This is a coherent group action: quadratic character is invariant under each field automorphism, so the sign χ(det A) multiplies under composition. Average arc disagreements from the original tournament over this twisted group action (no cut switches).

**Exact minimum.** For n=2 and q≡3 mod 4 it is
```
(q²−1)(q−2)/4.
```
For n≥3, or for n=2 and q≡1 mod 4, it is (q^n−1)(q^n−2)/4, half the edges. The first case is attained by one explicit rule on all independent pairs, with any orientations on dependent pairs.

For the lower bounds use the same orbit argument as ordinary orientation averaging, now with the coherent converse twist. An orbit is completely symmetric in its two possible signs exactly when some setwise stabilizer of an edge reverses its twisted sign. Then it costs one half per constituent edge for every orientation. A dependent pair has a linear map fixing both endpoints and acting by any chosen determinant on a complementary dimension, so is always frustrated. The same argument applies to independent pairs in dimension ≥3. For independent pairs in dimension two with q≡1 mod 4, swapping the basis points gives determinant −1, a square, so the swap reverses the twisted sign as well.

For q≡3 mod 4 in dimension two, choose a nonzero alternating area form ω and orient x→y on independent pairs precisely when χ(ω(x,y))=1. This is anti-symmetric because −1 is nonsquare, and transforms coherently under every relevant comparison: ω(A F(x),A F(y))=det(A) F(ω(x,y)) in the chosen coordinate basis. Thus those pairs contribute zero. There are (q²−1)(q−2)/2 dependent unordered pairs; their mandatory half cost gives the result.

Example: on the eight nonzero F_3² labels the ordinary semilinear average minimum is 14. The determinant twist drops it to 2. At q=27 the corresponding two costs are 127,946 and 4,550. The difference is not a better approximation to a fixed tournament under an arbitrary rewrite: it comes from selecting a single multiplicative sign rule, and retaining a physical two-variable area that changes under that rule.
