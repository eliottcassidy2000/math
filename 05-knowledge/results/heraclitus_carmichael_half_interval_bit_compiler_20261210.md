# Half-interval checksums give a larger positive Carmichael interface gap

Extend [Cauchy's four-cycle tensor interface](https://github.com/eliottcassidy2000/math/commit/f0ba278256b33213bd0fe8b47dd10154d0c35e16) to alphabet \(k=2^u\ge4\), and use \(d\) checksum coordinates and \(r\ge4\) visible marks. On a full numerical prime prefix there is a pair of targets whose normalized two-grade count polynomials agree on every proper marked projection and whose full all-maximal marked word disagrees on the next grade. At a cut with at least two marks on each side, the exact signed and nonnegative polynomial interface ranks are respectively
\[
 (k/2+1)^d+1,\qquad k^d+1.
\]
The construction needs only \(O(rd\log k)\) optional labels and designated rows, even as \(k\) varies. The ratio of the exponential bases approaches two. This is still a prefix-interface obstruction, not a claim about larger-prime repairs.

## Half-interval support

Let \(G=(\mathbf Z/k)^d\), \(I=\{0,\ldots,k/2-1\}\), \(b_*\) the word having every coordinate \(k-1\), and \(s(b)=\sum_i(b_i-(k-1)\mathbf1)\) in \(G\). With color \(c\in G\) prescribe the profile
\[
 z\,{\bf1}_{b=b_*}+z^2\,{\bf1}_{s(b)+c\in I^d}.
\]
Omitting any visible mark makes the checksum uniform, so proper projections depend only on \(|I^d|\), not on \(c\). At \(b_*\), taking \(c=0\) versus a color with its first coordinate \(k/2\) changes grade 2 and leaves the unique grade-one witness.

Reverse the column-checksum sign: the ordinary one-coordinate matrix is \(P_{xy}={\bf1}_{y-x\in I}\). It is circulant with symbol \((1-X^{k/2})/(1-X)\), which vanishes on exactly \(k/2-1\) of the \(k\)-th roots of unity, giving signed rank \(k/2+1\). Tensoring gives ordinary signed rank \((k/2+1)^d\). On each side choose a non-reserve word for each checksum (checksum zero is achievable with two digits changed by \(-1,+1\) relative to \(k-1\), interpreted modulo \(k\)). Append the reserve words. Subtract the corresponding checksum-zero row and column to isolate \(z\), adding one signed dimension.

The \(k^d\) ordinary diagonal cells form a positive fooling set. For distinct checksum vectors, some coordinate has nonzero difference, and that difference and its negative cannot both be in the half-interval \(I\). Hence at least one crossed cell is zero, so a nonnegative rank-one term can serve at most one diagonal cell. To supply grade 1 at the reserve corner needs a separate term: if its two corner polynomial orders sum to 1, every nonzero ordinary factor on either side must start high enough to keep the adjacent off-corner entries at order at least 2, forcing its ordinary block to start at order at least 3. The ordinary block contains only grade 2, so this term cannot help there. One term per checksum on the left and one reserve term attain the lower bound.

## Bit compilation into the prefix

Use a Boolean circuit to add the \(u\)-bit inputs modulo \(2^u\), using ripple carry and discarding the last carry. The constants \(-(k-1)\) and the color add no more than another linear number of bit gates. For each coordinate the half-interval test is just that the high bit of its final \(u\)-bit sum is zero. AND the \(d\) tests for the ordinary flag, and AND all bits of the visible word for the reserve flag. This circuit has \(O(rdu)\) gates and wire uses. Its wire values are uniquely determined by the visible word and color.

Use the [streamed selector/link-row realization](https://github.com/eliottcassidy2000/math/commit/eebe5e8cc53dce5941d1b25c7d339f7790a769c9) locally at the bit level. Each input bit has two possible labels; each bounded-fan-in gate has one label per valid truth-table row. A selector row forces exactly one label; a wire row forces equality of the output bit and the corresponding gate input bit by having one side contribute that bit and the other its complement, to residual 1. Count separate link rows for separate uses. Each input bit contributes its packed power of 2 times the bit to its visible mark row (or the single color row), and only its own input label does so. Thus the row encodes its entire \(G\)-value without carries. Finally a selector with the two computed flags as inputs accepts either a reserve mode of grade 1 when its flag is on or an ordinary mode of grade 2 when its flag is on. When both flags hold, the two terminal labels give the two monomials. Every other selector has constant grade 1. Given word, color and mode there is exactly one allowed roster, so no extra multiplicity is introduced.

The nonnegative debit rows are implemented on the *full* prime prefix exactly as in the cited construction, with designated primes too expensive to absorb a residual in the grades being read and the intervening primes forced. Only the two displayed grades of the restricted exact profile are being read; higher grades of the full fibers are not bounded or identified. The arithmetic size of the smallest usable cutoff is not bounded here. The count \(O(rd\log k)\) is for optional labels and designated rows, not the total number of primes in that cutoff.

Archive prompts: [the residue/monoid split](https://github.com/eliottcassidy2000/math/commit/a76d055e2538c940255f37db00345339a6b92d5b) suggested maximizing lost Fourier modes without changing the visibly positive interface; [the linked checksum](https://github.com/eliottcassidy2000/math/commit/eebe5e8cc53dce5941d1b25c7d339f7790a769c9) suggested replacing a whole-alphabet transition table by bit-sized truth tables.
