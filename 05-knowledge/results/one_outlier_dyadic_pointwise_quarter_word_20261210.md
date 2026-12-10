# Every odd dyadic phase occurs to quarter-word precision

December 10, 2026. Refines the [linear-resolution half-turn bound](https://github.com/eliottcassidy2000/math/commit/1e23399c90f4205005eff9a0a97610fa115439dc) and the [three-block linear mixing proof](one_outlier_dyadic_mixing_linear_precision_20261210.md). Instead of stopping at three consecutive blocks, concatenate the same reversed Fourier coupling through an entire chain. The gain is **relative error at every residue**, not just small total variation.

Fix arbitrary leading and trailing attachment bits for a one-outlier tournament on a transitive backbone. Leave a contiguous middle of \(L\) independent fair bits, and let \(p_b=\Pr(H\equiv b\bmod 2^k)\) for odd b. If \(k\ge2\) and \(4k\le L\), then
\[
  \max_{b\ {\rm odd}}\left|2^{k-1}p_b-1\right|
   \le 2^{-\lfloor(L+2)/4\rfloor/2}+(k-2)2^{-L/30}.
\]
In particular every odd residue occurs for large L, uniformly in the chosen endpoints, even at quarter-word precision. This is stronger than the previously established low-bit coverage scale; it does not assert that every integer is represented. If only total variation is needed, the same chain gives the better exponential estimate
\[
  d_{\rm TV}\le \tfrac12\sqrt{2^{-\lfloor(L+2)/4\rfloor}
                             +(k-2)2^{-L/12}}
 \qquad(3k\le L).
\]

## Local Fourier operators concatenate without buffers

As in the earlier argument, \(Y=(H-1)/2=\sum_{i<j}a_{j-i}x_i(1-x_j)\), where \(a_1=a_2=1\) and \(a_d=2^{d-2}\) for \(d\ge2\). At a character of exact order \(2^j\) with \(j\ge2\), put \(h=j+1\), \(D=2^{j-1}\). Partition the free segment into \(s=\lfloor L/h\rfloor\) **contiguous** full blocks of length h. Condition their first and last bits and all bits outside those blocks.

Interactions between nonadjacent blocks vanish modulo \(2^j\): their minimum separation is \(h+1=j+2\). Between adjacent blocks, the conditioned end bits eliminate the exceptional distance-one term, and the remaining cross term is exactly \(-2R_i N_{i+1}\), where \(R_i,N_i\) are the reverse and forward place-value readings of block i's \(j-1\) free bits. Both readings are bijections of the same D-element set. All within-block effects and interactions with fixed bits can be absorbed into arbitrary unit-modulus multipliers on individual blocks.

On each uniform D-element block space use normalized counting measure. Its transition to the next block has kernel
\[
     K(u,v)=\exp(-2\pi i t R(u)N(v)/D)
\]
for t odd, and acts by normalized averaging in v. This is a normalized discrete Fourier transform with rows and columns permuted, so its \(L^2\) operator norm is exactly \(D^{-1/2}\). The conditional character expectation is the scalar product of constant boundary functions with the chain of these operators and diagonal unitary multipliers. Hence its absolute value, uniformly in the conditioning, is at most
\[
                  D^{-(s-1)/2}.
\]
There is no need for the forward and backward readings **within** a block to be independent; the separate row and column permutations suffice.

For the single order-two character take length-two adjacent pairs separated by two fixed bits, as before. The cross-pair terms vanish; each two-point Fourier factor is \(2^{-1/2}\). This yields the contribution \(2^{-\lfloor(L+2)/4\rfloor/2}\).

## Sum the right norm for the question

There are \(D\) characters of order \(2^j\). In the pointwise inversion bound, their total contribution is at most
\[
             D\cdot D^{-(s-1)/2}=2^{-(s-3)(j-1)/2}.
\]
If \(4k\le L\) and \(j\le k-1\), then \(s\ge4\). Furthermore \(L<(s+1)(j+1)\), \((s-3)/(s+1)\ge1/5\) and \((j-1)/(j+1)\ge1/3\), so \((s-3)(j-1)/2\ge L/30\). Summing gives the relative error bound. The right-hand side tends to zero; positivity follows residue by residue, without paying a separate factor equal to the size of the residue space.

For total variation use squared Fourier moduli instead. The contribution of the same character order is at most \(D^{-(s-2)}\), and under \(3k\le L\) we have \(s\ge3\) and \((s-2)/(s+1)\ge1/4\). This gives the \(L/12\) exponent by Parseval. The final bijection \(Y\mapsto1+2Y\) makes these precisely the claimed odd-residue bounds for H.

As one concrete consequence, in any interior macroscopic interval of the product law one can choose fixed normalized end bits forcing a subinterval, then realize every odd residue modulo \(2^{(1/4-o(1))n}\) with those very ends. This follows by taking an interior product of two attainable end readings and using end lengths tending to infinity but \(o(n)\). Matching a particular exact integer still needs the remaining digits; the result isolates a substantial scale at which neither congruences nor the large-scale score obstruct simultaneous realization.
