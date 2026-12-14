# Quadratic Frobenius on projective subset classes: an exact cycle index

Let \(s=2^m\), \(m\ge1\), \(q=s^2\), \(L=\operatorname{PGL}_2(\mathbf F_q)\), and \(\sigma(x)=x^s\). The [F₁₆ atlas census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) is the \(s=4\) case of the following all-size formula. On the \(q+1\) points of the projective line the coset \(L\sigma\) has precisely these types, with multiplicities given as fractions of \(|L|\):

| Type of square over the subfield | Cycle lengths and multiplicities | Fraction |
|---|---|---:|
| identity | \(1^{s+1}2^{(q-s)/2}\) | \(1/[s(s^2-1)]\) |
| nonidentity unipotent | \(1^1 4^{q/4}\) | \(1/s\) |
| split order \(n>1,\ n\mid s-1\) | \(1^2 n^{(s-1)/n}(2n)^{(q-s)/(2n)}\) | \(\varphi(n)/[2(s-1)]\) |
| nonsplit order \(n>1,\ n\mid s+1\) | \(2^1 n^{(s+1)/n}(2n)^{(q-s-2)/(2n)}\) | \(\varphi(n)/[2(s+1)]\) |

Here “split” means the two eigendirections lie on the subfield line; both lie over \(\mathbf F_q\) in either case. For each row substitute \(j^a\mapsto(1+z^j)^a\) and take the weighted sum. The coefficient of \(z^k\) is the number of \(L\)-orbits on \(k\)-subsets that \(\sigma\) fixes. This is twisted Burnside averaging, as in the atlas. For \(s=4\) the four coset counts are exactly 68, 1020, 1360, 1632 and reproduce the atlas. For \(s=8\) the counts in table order (split \(n=7\), nonsplit \(n=3,9\)) are 520, 32760, 112320, 29120, 87360.

## Elementary derivation of the cycle index

If \(\gamma\in L\sigma\) has square \(h\) of odd order \(n\) (identity included), let \(a=h^{(n+1)/2}\) and \(\tau=a^{-1}\gamma\). Then \(a^2=h\), \(\tau^2=1\), and \(a\) commutes with \(\tau\). Any such semilinear involution can be conjugated to \(\sigma\) over \(\mathbf F_q\): lift it to \(M\sigma\) on two-dimensional vectors, with \(M\sigma(M)=cI\). The scalar \(c\) is in \(\mathbf F_s^\times\), and multiplying \(M\) by a scalar of norm \(c^{-1}\) makes the lift an involution. Its fixed vectors span the ambient space: for any \(v\), both \(v+\tau v\) and \(\alpha v+\sigma(\alpha)\tau v\) are fixed, and solve for \(v\) when \(\alpha\notin\mathbf F_s\). Thus there is a fixed basis. The projectivities commuting with \(\sigma\) are exactly \(\operatorname{PGL}_2(\mathbf F_s)\): each is determined by its images of any three subfield points and these images also lie in the subfield.

The decomposition \((a,\tau)\) is recovered uniquely from \(\gamma\). Consequently the odd-square elements are parametrized up to \(L\)-conjugacy by the conjugacy classes of odd-order \(a\) in the subfield projective group, and the centralizer of \(\gamma=a\sigma\) in \(L\) is the subfield centralizer of \(a\). Split elements are classified by a multiplier of order \(n\) in \(\mathbf F_s^\times\), up to inversion, with centralizer of size \(s-1\). In the nonsplit case the same description uses the cyclic norm-one group of order \(s+1\), with centralizer \(s+1\): either description follows by choosing the two eigendirections, with swapping them inverting the ratio. In the nonsplit case Frobenius interchanges the eigendirections, which forces the ratio to have norm one, and the commuting rational projectivities are the multiplicative group of the quadratic field modulo subfield scalars. This gives the factors \(\varphi(n)/2\). The \(a\)-orbits away from the two eigendirections have length \(n\). Among these points the odd cycles of \(a\sigma\) are precisely on the subfield line, since \((a\sigma)^n=\sigma\); all other such cycles have length \(2n\). This proves the two semisimple rows and the identity row.

In characteristic two an even-order square must be a nonidentity unipotent. Conjugate it to \(h:x\mapsto x+1\). Since \(\gamma\) commutes with \(h\), it preserves its unique fixed point at infinity, and the affine semilinear formula must be \(x\mapsto x^s+b\). The square condition is \(b^s+b=1\). Every two solutions differ by a translation conjugacy over \(\mathbf F_q\), since the trace map is onto \(\mathbf F_s\); the commuting projective translations are exactly those with increment in \(\mathbf F_s\). The single conjugacy class therefore has size \(|L|/s\), and any point other than infinity has period four because its square is moved. This proof is direct; the general norm-coset viewpoint is [Shintani descent](https://www.math.nagoya-u.ac.jp/~shoji/papers/symsl.pdf).

## The first possible moved size collapses to four outside F₁₆

The number of exchanged pairs of *four-subset* projective classes is
\[
\frac{(s-2)^2-4\mathbf 1_{m\ {\rm even}}}{12}.
\]
Indeed, a four-set is classified by its cross-ratio up to the six anharmonic transforms on \(\mathbf F_q\setminus\{0,1\}\). Ordinary Burnside gives \((q+2)/6\) classes: the three involutions have no fixed points there, and each order-three transformation has the two roots of \(x^2+x+1\). For the \(\sigma\)-coset, the identity contributes \(s-2\); each involution contributes \(s\) (for the inverse transform solve \(x^{s+1}=1\) and discard 1; the three are conjugate); each order-three transform contributes two if \(m\) is even and zero otherwise. For the last assertion, squaring \(g\sigma\) first forces a root of \(x^2+x+1\), then \(\sigma\) fixes those roots exactly when \(m\) is even. Subtract the twisted average from the ordinary one and divide by two.

The projective group is triply transitive. Thus if \(s\ge8\) the first move is already at size four (three exchanged pairs for \(s=8\)); if \(s=4\) it is at size six by the atlas, and if \(s=2\) no subset orbit moves, by complementation. These are projective orbit statements. They do not extend the separate five-phase Grassmann rigidity classification to arbitrary field exponents or provide an absolute shtuka.
