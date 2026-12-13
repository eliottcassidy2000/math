# A parity filter at the 128-row seam’s 944 endpoint

**Superseded as a bound:** [the unrestricted optimum is now 960](https://github.com/eliottcassidy2000/math/commit/9fe8953faf958c594d4587bde420f9830d71384f). The conditions below are retained to explain why the older 944-endpoint relaxation was too weak. The upper bound is a pullback, and any 944-error board must avoid optimal 64-row halves. This note does not improve the unrestricted bracket. It proves that any 944-error board needs at least one pair of opposite halves totaling **476 or more**. The first step isolates the only possible shape under the contrary cap:

> If a 944-error board has every opposite-half total at most **474**, its directional parity is nonzero; its parity normal has opposite-half total **472 or 474**. Moreover the normals with **odd half-excess** form one affine hyperplane of 64 points, not containing zero. If the total at the parity normal is 472, that normal lies outside this affine hyperplane; if it is 474, it lies inside.

The last step rules out that affine parity support under the cap. As all halves have even error counts, a total of at least 476 forces at least one half with 238 or more errors.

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

## The large word rules out the affine support under the cap

Let \(d_0\ne0\) be the direction that evaluates to one on the 64 odd-excess columns. Write \(M_o\) for the sum of their excesses. The same deficit comparison gives \(M_o\ge320-D\). The code word in direction \(d_0\) has \(W(d_0)=M_o+16\ell(d_0)\). For \(a_\ell=4\) one has \(D\le80\) and \(\ell(d_0)=0\), so its weight is at least 240, hence at least 256 by divisibility. For \(a_\ell=5\) one has \(D\le112\) and \(\ell(d_0)=1\), giving weight at least 224. In either case this nonzero word contributes at least \((224-128)(224-160)=6144\) to the unaveraged quadratic slack.

But the total slack *after subtracting the zero word* is exactly
\[
  128(\operatorname{Var}W-256)-20480
   =32\bigl(\textstyle\sum c_h^2-1664\bigr)
   =32(32a_\ell-48-D).
\]
Since \(a_\ell\le5\) and \(D\ge48\), it is at most 2048. This contradiction proves \(\max_h a_h\ge6\). No numerical search or code classification is used.

At cap six there is one further quick filter. If the parity support is nonempty, each of its 64 odd entries contributes at least five to \(D_6=6A-\sum a_h^2\), so \(D_6\ge320\). Zero directional parity would require \(D_6\le1632-1408=224\), hence all excesses must be even in that case. Nonzero directional parity gives \(D_6\le224+32a_\ell\); if the support is nonempty, this demands \(a_\ell\ge3\), and equality at \(a_\ell=3\) fails because that entry alone contributes nine rather than five. Thus under cap six, a nonempty odd support demands nonzero directional parity with \(a_\ell\ge4\). This is a filter, not an exclusion of cap six.
