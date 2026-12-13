# A parity filter at the 128-row seam’s 944 endpoint

The unrestricted bracket is [944–960 at 128 rows](https://github.com/eliottcassidy2000/abstract-structures/blob/71748fd472a858d9165e51e3506cf46055ee7b42/matrix-tournament/additive-seam-post-optimum-gap-and-128-floor.md). The upper bound is a pullback, and any 944-error board must avoid optimal 64-row halves. This note does not improve the unrestricted bracket. It restricts the only surviving low-excess shape:

> If a 944-error board has every opposite-half total at most **474**, its directional parity is nonzero; its parity normal has opposite-half total **472 or 474**. Moreover the normals with **odd half-excess** form one affine hyperplane of 64 points, not containing zero. If the total at the parity normal is 472, that normal lies outside this affine hyperplane; if it is 474, it lies inside.

In particular, any 944-error board either has a pair of opposite halves totaling at least 476, or has this affine parity support. The description does not construct a board.

## Reduction and the second moment

Each 64-row affine half of a 944-error board has at least 232 errors by the [post-optimum gap](https://github.com/eliottcassidy2000/abstract-structures/blob/71748fd472a858d9165e51e3506cf46055ee7b42/matrix-tournament/additive-seam-post-optimum-gap-and-128-floor.md) and the rigid-half cross bound. At every nonzero normal \(h\) write the sum of the two half-errors as \(464+2a_h\). The [general Walsh reduction](https://github.com/eliottcassidy2000/math/blob/539957d2a8d8d565c566bf8672338591bf9b9bc6/research/additive_seam_64_divisible_lengths_216_floor.md) gives
\[
 A=\sum a_h=(63\cdot944-464\cdot127)/2=272.
\]
For nonzero directional parity \(\ell\), set \(c_h=a_h+16\,1_{h=\ell}\); for zero parity set \(c_h=a_h\). With \(c_0=0\), the weights \(W(d)=\sum_{h(d)=1}c_h\) are divisible by 32. Their means are 144 and 136 respectively, and their variance is \(\sum c_h^2/4\). The polynomial \((W-128)(W-160)\) is nonnegative on the possible weights. The zero word contributes at least \(128\cdot160/128=160\) to its mean. Therefore \(\sum c_h^2\ge1664\) in the nonzero-parity case, and \(\sum c_h^2\ge1408\) in the zero-parity case.

Assume \(a_h\le5\) everywhere. Then \(\sum a_h^2\le5A=1360\), which rules out zero parity. If every \(a_h\) is even, \(\sum a_h^2\le4A=1088\) and \(a_\ell\le4\), so \(\sum c_h^2\le1088+256+128<1664\). Thus the parity support is nonempty.

## Parity is affine, not an arbitrary sparse pattern

Successive polarization of \(W(d)\equiv0\bmod32\) shows that the odd columns of \(c\) annihilate every squarefree coordinate monomial of degrees 1 through 5 over \(\mathbb F_2\): the order-\(r\) difference of an evaluation bit carries a factor \(2^{r-1}\) times the product of the \(r\) evaluations. The degree-zero condition follows from the even total length. Therefore the function \(v(h)=c_h\bmod2=a_h\bmod2\) has Boolean polynomial degree at most one. To see this directly, write it in squarefree algebraic normal form. For an index set \(I\) of size at least two, test the monomial on the complementary coordinates, of degree at most five; the resulting inner product is the sum of the coefficients over supersets of \(I\). Descending from large index sets forces all coefficients of degree at least two to vanish. Because \(v(0)=0\) and \(v\ne0\), its support is exactly the 64-point affine hyperplane of a nonzero linear form.

Write \(D=5A-\sum a_h^2=\sum a_h(5-a_h)\). Since there are 64 odd entries and \(5-a_h\le a_h(5-a_h)\) at each odd entry, \(320\le A+D\), so \(D\ge48\). In fact \(D>48\) if \(a_\ell=3\), because that entry contributes \(6\) to \(D\) but only \(2\) to the difference \(5\cdot64-A\). The moment inequality also gives
\[
 D\le 1360+256+32a_\ell-1664=32a_\ell-48.
\]
For \(a_\ell\le2\) its upper bound is at most 16, and for \(a_\ell=3\) it is 48; both are excluded. Thus \(a_\ell=4\) or \(5\), giving the claimed totals and support membership.

At the next step one can put the affine parity support in a fixed coordinate chart and enforce the actual degree parity, rather than only these divisible column sums. That would address the low-excess branch, not the high-excess one.
