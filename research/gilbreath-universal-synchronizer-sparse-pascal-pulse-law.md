# Exact pulse counts sharpen the universal Gilbreath synchronizer

For the [universal append word 1,2,2,…](./gauss-gilbreath-universal-cap-two-synchronizer.md), the settled predecessor of old position j is a binary sequence satisfying Δ^j z=1 (Δ=1+S, invertible indexing of the time direction makes no difference). Put M_j equal to the least power of two at least j+1. Every full block of M_j consecutive settled time slots contains at least
```
w_j = 2^popcount(M_j−1−j)
```
incoming ones. This is the exact minimum for the Pascal recurrence alone, not a claim that the worst phases are reachable from a particular prime prefix.

To see this, Δ^(j+1)z=0 and Δ^M=1+S^M imply period M for the settled sequence; one may extend using the monic binary recurrence. In the ring F₂[x]/(x^M−1)=F₂[x]/(x+1)^M a period with Δ^j z=1 is precisely a polynomial of exact (x+1)-adic order v=M−1−j: the all-ones period polynomial is (x+1)^(M−1). Multiplication by a unit to reverse the shift convention leaves this order unchanged.

The minimum weight at exact order v is 2^popcount(v). Split a word into two halves A+x^(M/2)B. If v≥M/2, then A=B and the weight doubles while v decreases by M/2 in the shorter word. If v<M/2 then A+B has exact order v, since x^(M/2)−1 is divisible by (x+1)^(M/2); the weight is at least that of A+B. Both bounds are attained (use identical halves in the first case and a zero half in the second). This is the equal-half versus XOR split of the [linear-time boundary-code fold](./gilbreath-boundary-code-linear-fold-and-158-ceiling.md), here applied to a single exact valuation layer rather than a whole kernel.

Once the first j old positions cool, the next position needs at most H−1 incoming ones. Thus a universal cooling bound is
```
sum_{j=0}^{n−1} min( (j+1)(H−1), M_j ceil((H−1)/w_j) ).
```
The first term at each stage is the earlier zero-run bound. In particular the new bound is O(H n^(log₂3)+n²): on a full dyadic block M/2≤j≤M−1, the sum of M/w_j is M(3/2)^(log₂ M−1), while the sums of the rounding allowances M are O(n²). This improves the height-dependent part of the old quadratic bound. The append word is still synthetic, not a sequence of consecutive prime gaps.
