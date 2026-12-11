# Binary quadratic punctures: a carry kills the largest candidate in every higher rank

Use the [binary affine read lift condition](https://github.com/eliottcassidy2000/math/commit/d1366b8cffbbdf2ef59e275ae642e40ceefe1d5c). Let \(Q\) be any nondegenerate quadratic on \(\mathbb F_2^{2m}\). Consider either bank of normals \(S\) consisting of all **nonzero** points on one of its two levels; zero is the constant, always-visible channel. The affine and constant top layers are absent. At the next candidate exponent \(2^{2m-3}\), a quadratic residue is visible in the formal Reed–Muller bound, but:

* for the zero-level bank it cannot lift when \(m\ge3\);
* for the one-level bank it cannot lift when \(m\ge4\).

Thus the six-bit zero-side carry is systematic and occurs for either Arf type. At six bits the one side does behave differently (it can retain this layer); that split cannot persist at the highest quadratic layer in larger even ranks. These claims do not determine all the lower Smith layers.

## Reduction to a single candidate

For \(m\ge3\) the only quadratic polynomials vanishing on \(\{Q=1\}\) are 0 and \(1+Q\). In hyperbolic pair coordinates, fix a third pair at \(11\) and vary two other pairs independently over \(00,01,10\). This forces the four cross coefficients between them to vanish. After all cross terms vanish the same tests force the linear terms to vanish, and the one-active-pair points force all matched coefficients to equal the constant. A quadratic vanishing on the hyperbolic zero level is instead a multiple of \(Q\): vary two pairs over the same zero triples with all others zero to clear the cross and linear terms, then use two active pairs to equate their matched coefficients. An elliptic quadratic is obtained, up to linear coordinates and constant shift, by translating the last hyperbolic pair, so the two assertions transfer. There are no nonzero affine polynomials in either vanishing space.

The read lattice is invariant up to unimodular equivalence under a translation of the **visible Fourier set** to another set containing zero. Indeed its generators can be written as one anchor character and halves of differences of the other characters from that anchor. Anchor changes preserve the lattice, and physical multiplication by a sign character implements translation. Translate the one-level visible set plus zero by a nonsingular vector \(b\) in the last pair. In the new frame it becomes the zero set of the opposite Arf type plus a single exterior point \(b\). The quadratic candidate on this enlarged set is still \(1+Q\): before the translation, a polynomial vanishing on the nonzero zero level also vanishes at zero, by summing over a three-dimensional totally singular space. Such a space exists on either type when \(m\ge4\). The optional added point has even lift coefficient. Below we annihilate it explicitly by a multiplier in a different pair, rather than inferring that its carries vanish.

## The higher factorial carry

Write the integer lift \(J\) of \(Q\) as the sum of the \(m\) local pair indicators. For a hyperbolic pair use \(x_i y_i\); for an elliptic pair use \(x_i+y_i-x_i y_i\). Each local indicator takes values 0 and 1 with odd multiplicities. On the zero level \(J\) is even. Put
\[
 F_k(J)=\prod_{i=0}^{k-1}(J-2i)=2^k k!\binom{J/2}{k},\qquad \eta=k+v_2(k!).
\]
For a proposed lift \(w\) of the nonzero quadratic residue, \(w\) is odd at every zero-level point. To forbid that lift it suffices to exhibit an integer polynomial multiplier \(H\) for which \(\sum w\,H F_k\) is \(2^\eta\bmod2^{\eta+1}\) but the prescribed lifted moments force divisibility by \(2^{\eta+1}\).

**Odd \(m=2a+1\), zero side.** Use \(k=a,H=1\). The parity of the normalized sum is \(\sum_l \binom{m}{2l}\binom la=1\bmod2\), by the mod-two binomial identity \(\binom{2a+1}{2l}\equiv\binom al\). The polynomial has degree at most \(2a\) in the bits, so at candidate \(e=2m-3\) the lifted moments require divisibility by \(2^{e+1-2a}=2^{2a}\). This strictly exceeds \(2^\eta\), since \(v_2(a!)=a-s_2(a)\), where \(s_2\) is binary digit sum.

**Even \(m=2a\), either side.** Pick a hyperbolic pair outside the last pair, and use \(H=x_1y_1\), \(k=a-1\). This kills the added exterior point if present, and forces that selected pair to contribute 1 to \(J\). The remaining active count is odd, \(2l+1\); modulo two the normalized parity is the coefficient of \(T^{a-1}\) in
\((1+T)(2+T)^{a-1}\), hence 1. The degree is at most \(2a\), giving modulus \(2^{2a-2}\), strictly above \(2^\eta=2^{2a-2-s_2(a-1)}\) for \(a\ge2\).

**Odd \(m=2a+1\ge5\), one side.** In the translated chart take \(H=x_1\) from a hyperbolic pair outside the last pair, again killing the added exterior point. Use \(k=a\). The other \(2a\) pairs have odd active counts with even multiplicity modulo two, so the parity count comes only from their even counts \(2l\); it is again \(\sum_l\binom al\binom la=1\). Here use coefficient divisibility as well as degree. Expanding any integer polynomial \(F_a\) on the local 0/1 indicators, the coefficient of a product of \(j\) distinct indicators is the \(j\)-th finite difference of \(F_a\) at 0, a multiple of \(j!\). After multiplying by \(x_1\), each such term has degree at most \(2j+1\). The required moment sees that contribution as divisible by
\[
 2^{\,4a-1-2j+v_2(j!)}=2^{\,4a-1-j-s_2(j)} .
\]
For \(0\le j\le a\) and \(a\ge2\), this is at least \(2^{\eta+1}\): for \(j<a\) use \(j+s_2(j)\le2a-2\), and for \(j=a\) use \(a\ge2\) directly. Contradiction in all cases.

The obstruction is a factorial-moment carry tied to pairs of coordinates, not a lower bound obtained from the modular rank alone.
