# The tournament read and the exact Gilbreath mod-four carry cone

Let \(U_{2p}=A000568(2p)/2^p\), with [A000568](https://oeis.org/A000568) counting unlabelled tournaments. On the consecutive primes \(p_i\ge7\), write \(g_i=(p_{i+1}-p_i)/2\). The [archived normalized-bit calculation](./hadamard-a000568-third-normalized-bit-coprime-triples.md) gives \(U_{2p}\equiv(p-1)/2\bmod4\): only the unequal coprime two-cycle terms survive at this precision, and each odd product \(r(2p-r)\) is 1 mod 4. Therefore neighboring tournament words recover \(g_i\bmod4\) before any folding. The following exact lifting result extends the first-bit Rule 90 read and the [fourth tournament-bit carry test](./heraclitus-a000568-gilbreath-fourth-bit-quadratic-carry.md). The latter concerns conversion of a tournament nibble to a prime phase; the carries below concern absolute differences of actual integer heights after conversion.

## Exact orientation locations

Write \(x^0_i=g_i\) and \(x^t_i=|x^{t-1}_{i+1}-x^{t-1}_i|\), or start with any integer row. For each \(t\ge1\) let \(e^t_i\) be 1 exactly when the signed difference at that cell is odd and negative. With \(\Delta=S-1\) the signed forward difference, the identity \(x^t=\Delta x^{t-1}+2e^t\bmod4\) gives
\[
 x^D_0 = (\Delta^D x^0)_0+
   2\sum_{t=1}^D\sum_{j\subseteq_{\rm bits} D-t}e^t_j\pmod4.
\]
Indeed the remaining signed coefficients in the correction need only be read modulo two, where Lucas's theorem gives the submask condition. All carry addresses and their active parities are determined before the height comparisons. Signs at even cells never enter.

At \(D=2^h,\ h\ge1\), the signed term is simply \(x^0_0+2x^0_{D/2}+x^0_D\pmod4\). This follows from the valuation of the middle binomial coefficient (one) and all other inner coefficients (at least two). Thus on actual primes at most six named tournament two-bit registers supply the signed term; the remaining data are the orientation corrections, not further digits of this signed stencil.

## The exact odd-comparison budget inside the cone

There are exactly \(3^h\) cone cells: for each binary digit of \(k=D-t\), the pair \((k,j)\) can use \((0,0),(1,0),(1,1)\). Group them in triples with all higher bits fixed and only the lowest pair varying. The cell with even \(k\) and even \(j\) is the child of the other two cells at the previous row, with positions \(j,j+1\). The parity picture is therefore **a disjoint union of \(3^{h-1}\) XOR triangles** in these marked coordinates.

In each triangle either all parities are zero, or exactly two are one. At most \(2\cdot3^{h-1}\) individual signs can be active. This is exact over integer input rows, not just an abstract count: use a periodic input parity word 110. Every early parity row is a cyclic translate of a nonzero weight-two period-three word, and no two adjacent parent sites are both zero. Hence every triangle has exactly two active signs. Such a finite parity tape can be lifted to positive integer half-gaps; no assertion is made that all these tapes occur on consecutive primes.

A nonzero triangle can alternatively be read with one pooled bit, the XOR of its two active orientation flags. If both incoming edges are odd, this one bit is exactly whether their shared middle height is outside the interval of its two neighbors (both equalities are excluded by oddness). If one incoming edge is odd, the bit combines its direction with which incoming magnitude is larger. This gives an exact certificate using at most \(3^{h-1}\) such two-comparison packets, or at most twice as many individual orientation signs. It is not an information-theoretic lower bound on unrestricted queries, since signs across different triangles can be correlated.

In degree one modulo 2 the apex read has just the endpoint taps at a power of two. In degree two modulo 4 the signed part is still sparse, but its possible carries organize as an exact ternary collection of XOR triangles. The old [odd-period veto](./hadamard-gilbreath-sharp-all-odd-frequency-mask-exponents.md) makes the sharp period-three calibration a useful independent foil: a fixed common-origin mask bank cannot reproduce arbitrarily long stretches of that calibration. None of this bounds the integer apex or establishes the prime-2 wall.
