# The first Pfaffian-square defect is exactly triangle parity

December 10, 2026. In the [open/scalar Pfaffian ledger](tournament_open_port_pfaffian_cofactor_matching_products_20261210.md), the first tournament-dependent bit in an even principal Pfaffian square is particularly simple:
\[
\operatorname{Pf}(A_S)^2\equiv 1+8\,\#\{\text{cyclic triangles in }T[S]\}\pmod{16}
\qquad(|S|\text{ even}).
\]
Here \(A_{ij}=-A_{ji}=\pm1\) is the arrow matrix, and the empty Pfaffian is one. The same formula for an odd \(S\) holds for the augmented Pfaffian with a neutral all-ones port, because the port acts as a source or sink and creates no extra cyclic triangles.

There is an additional cancellation when these two ledgers are recombined. In the squarefree ring on the vertices, the full common-phase path series satisfies
\[
F_T(y,z)-F_{\mathrm{tr}}(y,z)
 \equiv 8 z^2\sum_{\rho\text{ cyclic triangle}}x_\rho \pmod{16},
\quad
F_T(y,z)=\sum_{\pi\text{ nonempty distinct list}}
 x_{\mathrm{supp}\pi}\prod_{i=1}^{|\pi|-1}(y+zA_{\pi_i\pi_{i+1}}).
\]
Thus on every support of size at least four the common signed path polynomial is **coefficientwise indistinguishable mod 16** from the transitive tournament, even while its individual local Pfaffian ledgers retain triangle parity. At order four this modulus cannot generally be raised to 32: setting \(y=z=1\) gives \(2^3H(T)\), and counts 1 and 3 differ by 16 in that scale.

## Local calculation

Order \(S\) and let \(E\) be the set of pairs flipped from the transitive arrow matrix with all upper entries \(+1\). The transitive Pfaffian on every even subset is one (expand the first row, which sums alternating signs). Multilinearity over perfect matchings gives, modulo eight,
\[
\operatorname{Pf}(A_S)=1-2L+4Q\pmod8.
\]
The coefficient of a flipped edge at positions \(i<j\) in \(L\) is \((-1)^{i+j+1}\), from the cofactor expansion. Modulo two, \(Q\) counts unordered disjoint flipped-edge pairs, because every matching cofactor has absolute value one and signs no longer matter. Squaring gives
\[
(\operatorname{Pf}(A_S)^2-1)/8
 \equiv \binom{L}{2}+Q\pmod2.
\]
For a sum of signed edge indicators, the binomial term counts all flipped-edge pairs modulo two plus the negative single summands (\(\binom{-1}{2}=1\)). Adding \(Q\) cancels the disjoint pairs. The negative single sign is equivalent to an odd number of positions strictly between \(i\) and \(j\). Hence each triple \(i<j<k\) contributes the indicator for its flipped long edge \(ik\), plus the three products of pairs of flipped edges in that triple. With bits \(b_{ij},b_{ik},b_{jk}\), this is \(b_{ik}+b_{ij}b_{ik}+b_{ij}b_{jk}+b_{ik}b_{jk}\) modulo two. It is one exactly for the two cyclic orientations, and zero otherwise. Every contribution is accounted for within one triple.

## Global cancellation

Use the scalar quotient \(F=N/(D-yN)\), where in the even ledger \(D\) the coefficient of \(x_S\) is \(z^{|S|}\operatorname{Pf}(A_S)^2\), and in the odd ledger \(N\) it is \(z^{|S|-1}\) times the augmented square. This identity follows by applying the determinant lemma at the all-ones port to the skew resolvent and then adding the \(y\)-join by rank-one update; expanding the squarefree resolvent retains only distinct lists. Let \(D_0,N_0\) be the transitive ledgers, and write \(D=D_0+8d,\ N=N_0+8q\pmod{16}\). Linearizing gives
\[
F_T-F_{\rm tr}=
8\,\frac{D_0 q-N_0d}{(D_0-yN_0)^2}\pmod{16}.
\]
The quotient on the right is needed only mod two. Modulo two all positive-degree squarefree monomials square to zero, so \(D_0^2=1,\ N_0^2=0\) and the denominator square is one. For a fixed cyclic triangle \(\rho\), its contribution to \(q\) is \(z^2x_\rho D_0|_{\rho^c}\) since the remaining subset has even size; its contribution to \(d\) is \(z^4x_\rho N_0|_{\rho^c}\) since the remainder has odd size. Multiplication by \(x_\rho\) automatically restricts any other factor to the complementary vertices. The normalized difference from that triangle is thus \(x_\rho(z^2D_0|_{\rho^c}^2-z^4N_0|_{\rho^c}^2)=z^2x_\rho\), with no surviving supersets. Summing proves the congruence. This explains an exact loss in the common report in terms of cancellation between two encodings, rather than loss of the triangle bit in either input.
