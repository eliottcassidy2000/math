# Nesting does not shrink the local factor language of shifted Lucas banks

Use the [shifted-mask atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/84ddea2c6c943065f972a45c48467469f25966e3/abstract-concepts/gilbreath-bounded-charge-odd-frequency-veto.md), [Euclid's exact common-path inequalities](https://github.com/eliottcassidy2000/math/blob/30bde7b662ea48e2a82f22d33428e51f5e8d832f/research/euclid-gilbreath-multiple-gate-nesting-and-sharp-polynomial.md), and [Cauchy's independent carry example](https://github.com/eliottcassidy2000/math/blob/cccf150786e63df019e48a373e97debac552fc32/research/cauchy-gilbreath-two-shifted-lucas-masks-period-three-growth.md). Our earlier [nested octal example](https://github.com/eliottcassidy2000/math/blob/ae3099fa65a20ae7a28cf6848324349095dcc793/research/lagrange-gilbreath-two-shifted-masks-third-frequency-power-obstruction.md) is an instance of a general embedding.

**Exact factor language.** Every finite factor of an XOR of r arbitrarily shifted Lucas masks appears unchanged inside an enclosing gate word whose marks lie on a *single path* with exactly r charged expansions. Conversely such factors already come from shifted XORs by the path criterion. The embedding preserves every read in the chosen window. It need not preserve the location of the window, the total depth, or height feasibility.

## Construction with explicit depth

Write the desired local factor in coordinates 0≤x<N as the XOR of masks
```
1[((x+d_j) AND k_j)=k_j],       j=1,...,r.
```
Choose a common power-of-two mask period B with all k_j<B. Replace d_j by residues in [0,B), which does not change the word. Put D=max d_j. Choose a power of two P≥B+N, and sort the masks by increasing d_j (any tie order).
```
u_j = D−d_j,
k'_j = k_j + 2^j P,      j=1,...,r,
X = sum_j 2^j P.
```
Take the enclosing gate word of length T=D+X+N, with masks W(k'_j,u_j)(i) from Euclid's note. In its window i=D+X+x, the jth argument is X+x+d_j, with 0≤x+d_j<P. Its added bit 2^j P is always set and its low digits are unchanged. So the translated window equals the original factor exactly.

The physical shifts u_j are decreasing. Successive depth differences are at least 2P−(B−1)>D, so u_(j+1)≤u_j≤u_(j+1)+k'_(j+1)−k'_j. Also u_j+k'_j≤T: the slack X−2^jP is nonnegative and k_j≤B−1, so for r≥2 the other added bit supplies all low slack. For r=1 replace T by T+B (or keep that padding in all cases). Thus the nesting criterion gives the required single path, and the enclosing depth is O(2^r(B+N)). Odd-prime phases, local Fourier sums, residue densities, and any finite local witness are preserved up to translating the window. The bound does not assert that the largest low mask is small compared with the desired window.

In particular Cauchy's independently shifted growth family is portable to a legal common path. No unconditional local obstruction proved *only* for path nesting can distinguish its local words from arbitrary shifted banks unless it also prices depth or placement. The integer height constraints are not used and remain a separate obstruction.
