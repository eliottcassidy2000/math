# One-outlier path counts mix through linearly many binary digits

December 10, 2026. Improves the [random-suffix square-root precision](https://github.com/eliottcassidy2000/math/commit/c6643739fdd851127ae48c19163308cf64bca5d6) and [uniform right-guard contraction](https://github.com/eliottcassidy2000/math/commit/1adc0e97f405ad6815f5aafc5cad50112900ac6d). The key change is to use two independent Fourier directions at the **same middle word**, one reading it forward and one backward, rather than only requiring constant contraction per window.

Fix arbitrary leading and trailing attachment bits, leaving a contiguous middle of length \(L\) independently fair. Let H count paths after adding the outlier to the transitive backbone. If \(k\ge2\) and \(3k\le L\), then \(H\bmod 2^k\) is exponentially close in total variation to the uniform law on odd residues:
\[
 d_{\rm TV}\le\frac12\left(2^{-\lfloor(L+2)/4\rfloor}
                  +(k-2)2^{-L/21}\right)^{1/2}.
\]
Thus a fixed positive fraction of the word's binary precision mixes. This is uniform in the fixed ends, and the low phase is jointly asymptotically independent of the macroscopic product variable when enough end bits are kept to read that variable. It does **not** assert coverage at full integer precision.

## Finite-range cut expansion

Use attachment bits \(x_i=1\) if the outlier beats old vertex i, in transitive order. The [even-path cut formula](https://github.com/eliottcassidy2000/math/commit/61bf3da9fa9a2027c2aac842e1768f36a9000ae4) gives exactly
\[
 Y=(H-1)/2=\sum_{i<j}a_{j-i}x_i(1-x_j),
 \qquad a_1=a_2=1,\quad a_d=2^{d-2}\ (d\ge2).
\]
An even-order path chooses an even-sized subset between the fixed endpoints; the complementary transitive tournament contributes one. For a character of exact order \(2^j\) on Y, interactions at distance \(j+2\) or longer vanish. This formula is valid whether or not the fixed endpoints are the normalized ones; reversing the bit convention merely complements the given endpoints.

## One three-block window gives two Fourier gains

Take \(j\ge2\), \(h=j+1\), \(D=2^{j-1}\), and three contiguous blocks \(A,B,C\) of h bits each within the random middle. Condition on all bits outside this window and on the first and last bit of each block. Between A and C there is no surviving interaction modulo \(2^j\), since the closest labels are distance \(h+1=j+2\) apart.

For each adjacent pair of blocks, the free cross terms factor. If t is the left interior index and s is the right interior index (both \(1,\ldots,h-2\) when indexing from zero), the coefficient is
\[
 a_{h+s-t}=2\cdot 2^{h-2-t}\,2^{s-1}.
\]
Hence the bilinear term between them is \(-2D_{\rm left}N_{\rm right}\), where \(D_{\rm left}\) reads its interior bits in reverse place-value order and \(N_{\rm right}\) reads its interior bits in forward place-value order. Each is uniform modulo \(D=2^{j-1}\) as the interior of its block varies. Interactions with fixed bits and interactions internal to each block can be arbitrary one-block phases; they need not be evaluated. The special distance-one edge is between conditioned end bits.

For odd t indexing this character, integrate out the interior of A. This gives a function \(f(N_B)\), the normalized discrete Fourier transform of a unit-modulus function of \(D_A\), with average squared norm \(1/D\). Independently integrate out C; this gives \(g(D_B)\) with the same average squared norm. The remaining block-B phase is unit modulus. Although \(N_B\) and \(D_B\) are two permutations of the **same** bits and usually not independent, Cauchy–Schwarz under their common distribution gives
\[
 \left|\mathbb E[\text{window phase}\mid\text{conditioned bits}]\right|
 \le \sqrt{\mathbb E|f(N_B)|^2\,\mathbb E|g(D_B)|^2}=1/D .
\]
The reversal here is useful rather than an error term: the two Fourier transforms each see a uniform register while the middle is shared.

## Count windows at each character order, then use Parseval

Place \(B_j=\lfloor(L+h)/(4h)\rfloor\) three-block windows in the middle, separated by \(h\) conditioned buffer bits. The closest interaction between different windows has distance \(h+1=j+2\) and is zero in the phase. Condition all buffers and boundaries, use the preceding bound independently in each window, and then uncondition. Thus every character of order \(2^j\) has modulus at most \(D^{-B_j}\).

For \(2\le j\le k-1\), the condition \(L\ge3k\) gives \(B_j\ge1\). As \(L<(4B_j+3)(j+1)\) and \(2B_j-1\ge(4B_j+3)/7\), it follows that \((2B_j-1)(j-1)\ge L/21\). There are \(D\) characters of that order, so together their squared moduli sum to at most \(D^{1-2B_j}\le2^{-L/21}\).

For the single order-two character, instead use adjacent two-bit windows separated by two fixed buffer bits. The mixed coefficient inside each pair is 1 modulo 2; the normalized two-point Fourier bound is \(1/\sqrt2\), independently of the one-bit phases. There are \(\lfloor(L+2)/4\rfloor\) such pairs and no cross-window interactions. Parseval and Cauchy–Schwarz give the stated variation bound after summing the character orders of \(Y\bmod2^{k-1}\). The bijection \(Y\mapsto1+2Y\) transfers it to odd H residues.

For the usual normalized words, fixing any ends that determine the product variable to \(o(1)\) and leave a positive fraction of the middle free therefore still allows linearly many mixed low bits. For example, fixing the first and last quarters leaves k about one sixth of the total length. Taking end lengths tending to infinity but \(o(n)\) gives any fixed \(k/n<1/3\), jointly with the product limit. The remaining exact-address problem is at a scale not explained by these coarse dyadic phases.
