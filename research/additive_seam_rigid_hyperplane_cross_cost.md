# A single rigid half forces the additive seam repair cost across the join

Suppose a binary additive seam on 2m addresses has one affine hyperplane H of m addresses whose error mask is exactly the eight-fiber pullback. Write r=m/8. The rows in the opposite hyperplane H' can be arbitrary (no degree bound). Then there are at least m²/8 bad cross-comparisons. This equals the cost of extending the three-bit pullback, so via the [unrestricted 32-row rigidity](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md), **any 64-row construction beating 224 errors must be nonoptimal on every one of its 32-row affine hyperplanes**.

Proof. Translate and put H at last coordinate zero; H' has last coordinate one. The difference of the restrictions of two covector rules with the same comparisons inside H is a common covector plus an alternating bilinear form on H. This follows by subtracting the value at zero, reading diagonal comparisons to zero, and then using symmetry to make each covector linear in its row address. Such a difference extends to an invisible correction on all 2m rows. We therefore assume the H-restricted covectors are exactly the standard three-bit rule L_y, with one additional free coordinate b(y), y∈H.

Use that rule as the reference on H' too, ignoring last coordinate. Its cross-error pattern from row x∈H' is the indicator δ_a(y) of one r-point fiber in H, where a is the three-bit address of x. Because the last coordinate of every crossing direction is 1, the extra covector coordinate on H contributes exactly b(y). The arbitrary deviation of the single row x in H' contributes an affine linear function of y. Hence the least possible number of cross-errors from that row, given b, is
```
d_a = distance(b+δ_a, RM(1,H)),
```
ordinary Hamming distance from the affine linear truth tables on H.

For a≠a', the function δ_a+δ_a' has weight 2r. Every nonzero affine word has weight at least m/2=4r; the triangle inequality therefore gives distance(δ_a+δ_a',RM(1,H))=2r. By adding nearest representatives this yields d_a+d_a'≥2r. Summing over all pairs gives Σ_a d_a≥8r. Each address a occurs r times in H', so cross error is at least 8r²=m²/8. Setting b=0 and keeping the reference attains it. For m=32, both halves require at least 48 errors by the unrestricted theorem. Thus any one optimal half forces 48+48+128=224 globally, even when the proposed construction has high Boolean degree.

## Even parity upgrades the unrestricted 64-row lower bound to 204

On any affine subspace H of dimension at least two, the XOR of the comparison values is zero: each row contributes its covector evaluated at the sum of all nonzero directions of H, which is zero. Since the number of edges is also even, the bad count inside H is even.

If a 64-row assignment has a 32-row hyperplane with 48 bad edges, the join theorem gives at least 224 total. Otherwise all 126 affine hyperplanes have at least 50 bad edges, not 49. Each edge is in exactly 31 such hyperplanes (the normal must be nonzero and vanish on its direction, which leaves 31 choices, each determining one offset). Therefore 31 M≥126·50, so M≥204. This is an unrestricted bound, still below the pullback upper bound of 224. The excess above 204 remains to be decided.

## Directional parity excludes equality at 204

If M=204, no half is optimal. For each nonzero binary normal n, the two parallel halves have a combined count 100+2k_n with k_n≥0 integral. Summing over normals gives Σ k_n=(31·204−6300)/2=12. Write N_d for the number of erroneous edges of direction d≠0, and set N_0=0. Its unnormalized Walsh transform at n≠0 is 2(100+2k_n)−204 = −4+4k_n, since exactly the directions annihilated by n are counted inside the two halves. At n=0 the transform is 204. Fourier inversion now gives, for d≠0,
```
N_d = (208 + 4 Σ_(n≠0) k_n (−1)^(n·d))/64.
```
The Fourier sum's absolute value is at most 12, so the integer N_d is either 3 or 4. Since all 63 counts sum to 204, exactly 48 directions would be odd. But direction parity is linear: the q/2 pairs of a fixed direction partition the addresses, so modulo two their error sum is simply d evaluated by the sum of all row covectors (the q/2 constant terms cancel). A binary linear bit is odd on either zero or 32 directions, not 48. Thus 204 is impossible. Total parity excludes 205, giving the unrestricted interval **206–224**.

## Divisible codes exclude 206 as well

Write M=204+2j<224. For each nonzero normal n the parallel halves contain 100+2k_n bad pairs altogether, k_n≥0, with Σ k_n=12+31j. Put c_d=Σ_(n·d=1) k_n. The same Walsh inversion gives N_d=4+2j−c_d/8 for nonzero d. The parity identity says N_d≡d·u mod 2 for a single vector u, the sum of all row covectors. Consequently c_d+8(d·u) is divisible by sixteen for all d.

Make a binary generator matrix with k_n copies of each nonzero normal n as columns, plus eight copies of u if u≠0. Every word has weight divisible by sixteen, and no coordinate is identically zero. For M=206 this is a full-length 16-divisible binary linear code of length 43 or 51. The [Kiermaier–Kurz effective-length theorem](https://arxiv.org/abs/1707.00650) requires the length to be a nonnegative integer combination of 16,24,28,30,31. Neither 43 nor 51 qualifies. For 43, parity requires one 31, leaving 12. For 51, it likewise requires one 31, leaving 20, which is not generated by the even lengths. Thus **208–224** is the unrestricted interval. This arithmetic constraint separates length obstructions from the untested physical existence of a near-optimal lift.

## Combining the code with the 52-error gap gives 216

Use [Euclid's exclusion of 50 errors at 32 rows](https://github.com/eliottcassidy2000/abstract-structures/blob/02e52e4eb6e6da11ae7ffd57b355b9860eb4a150/matrix-tournament/additive-repair-gap-at-thirty-two-rows.md). If M<224, each parallel pair of halves now has 104+2k_n errors, with k_n≥0. Put M=212+2j starting from the parity bound obtained by averaging. Then Σ k_n=10+31j. The same Walsh inverse is N_d=4+2j−c_d/8. Thus the effective length of a full-length 16-divisible binary linear code must be 10+31j or 18+31j. For j=0 the two lengths 10,18 are impossible; for j=1 the lengths 41,49 are impossible (the only odd generator is 31, again leaving 10 or 18). Hence the unrestricted interval is **216–224**. The two candidate code lengths at 216 itself, 72 and 80, really are allowed by the effective-length theorem, so this argument cannot simply be repeated for that value.
