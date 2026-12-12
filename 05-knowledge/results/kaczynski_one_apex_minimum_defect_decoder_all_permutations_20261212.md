# One minimum-defect apex count recovers both odd and even return cycles

[Gauss's marked count](./gauss_one_ternary_apex_count_recovers_odd_clock_20261212.md) recovers every odd cycle list from one evaluation. Even cycles prevent invariant tournaments. The correct extension is to take the **lowest nonzero coefficient of the disagreement enumerator**, not to remove even vertices. That one ternary-tag weighted integer still recovers the full cycle list, including its size, without factoring.

Let P be any permutation of the original sites. Add a fixed marked apex z and compare a tournament with its image under P fixing z. Among orientations with the fewest changed arcs, weight a tournament by t^(outdegree(z)). If c_l is the multiplicity of length l, the minimum number of changed arcs is the number of even cycles, and the weighted count is exactly
```
W_t = 2^O · prod_(l even) (l/2)^(c_l) · prod_l (1+t^l)^(c_l),
O = sum_i floor(l_i/2) + sum_(i<j) gcd(l_i,l_j).
```
The minimum itself need not be supplied to the decoder.

## Proof of the formula

On each orbit of unordered pairs under P, choosing the orientation at one position determines every other orientation if all orbit steps agree. When the full return exchanges the endpoints, one disagreement is required. One is sufficient, and choosing its position and the starting orientation gives exactly 2r assignments for an obstructed orbit of size r. An unobstructed orbit has exactly two zero-defect assignments. More generally the number at j defects on an orbit is 2 binom(r,j) if j has the required parity and zero otherwise: prescribe the violated steps and propagate one initial sign.

Between two disjoint vertex cycles there are gcd(l_i,l_j) unobstructed orbits. Within a length-l cycle there are floor(l/2) orbits, according to circular distance; just the antipodal orbit at distance l/2 is obstructed when l is even, and it has r=l/2. This proves the exponent and the factor of l/2. Apex edges to each cycle are one unobstructed orbit. They contribute 1+t^l independently at the minimum, because their constant orientation is free and costs no defects.

## Why the extra even-cycle factors do not fool the decoder

For t=3 and l≥2, a primitive prime divisor of 3^(2l)−1 exists by [Bang–Zsigmondy](https://doi.org/10.1007/BF01692444), since its only relevant base-three exception is exponent two. Its order is 2l; hence it is odd, divides 1+3^l, and cannot divide a shorter tag factor. The new point is that this prime is at least 2l+1, so it cannot divide **any** remaining seam-count factor j/2 with j≤l.

Strip off the 2-part of W_3. Sweep lengths down from its bit length, which bounds the longest cycle. At l≥2, repeatedly divide by the exact odd part of (1+3^l) times l/2 if l is even, or just by the odd part of 1+3^l if l is odd. This recovers c_l, and simultaneously clears the odd parts of the larger seam factors before trying smaller lengths. Once all genuine lengths are restored, divide the original count by their full known tag and seam factors. Let k be the number of recovered cycles and O_0 their original pair-orbit count. The remaining power of two has exponent
```
O_0 + (k+2)x + x(x−1)/2,   x=c_1.
```
It is strictly increasing in x, so gives the number of fixed sites. This takes polynomial time in the bit length of the count with ordinary integer divisions.

If the total number of sites is supplied, two tags suffice. With t=2 skip length three in the preceding scan. Bang–Zsigmondy's base-two exponent-six exception affects only length three; the primitive order-four prime for length two does not divide the unresolved length-three tag 9. Thus all lengths except 1 and 3 are first recovered, together with their seam factors. The residual 3-power gives x+2y and the residual size gives x+3y, where x and y are the multiplicities at 1 and 3. These determine both. The odd-only collisions from Gauss still apply to this larger class, so the minimal alphabets are still three without size and two with size.

This keeps a minimal signed seam instead of erasing even cycles. The [original unmarked tournament observer](https://github.com/eliottcassidy2000/math/commit/b9763137b98cd4c0b426462f90ab613d5e7e9342), the [orthogonal chord lemma](https://github.com/eliottcassidy2000/math/commit/2dfac402613ad6d478f6d4f1b7f917eb995a1a1c), and the [signed pair transfer for Rule 30](./kaczynski_rule30_signed_pair_transfer_exact_mixed_period_drops_20261212.md) give three different uses of the same order-two information: orbit counts, marked boundary reconstruction, and reversal of a local pair.
