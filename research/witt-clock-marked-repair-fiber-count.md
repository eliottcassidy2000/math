# Counting exact marked Witt repairs at every subsequent digit

The [repair radius](https://github.com/eliottcassidy2000/math/blob/9596b1a571fdef6c9b30fc377df7e7a7c0f2bce7/research/witt-clock-exact-marked-repair-precision.md) decides how many supplied digits can be retained. It does not count the distinct next-digit choices of the *clock actions* (basis matrices overcount them). Here is the full local count.

Keep the previous notation: \(R=W(\mathbf F_{p^m})\), the marked coefficient powers generate \(\langle g\rangle\), \(O=R^{\langle g\rangle}\) has residue degree \(b=m/h\), and \(r\) already specified exact columns are residue-independent. Fix \(1\le k\le\ell\) with repair possible through \(k\). Count distinct tuples of reductions mod \(p^\ell\) of exact repairs agreeing with the input mod \(p^k\) and fixing all those exact columns. For unrestricted invertible comparison matrices, the count is
\[
 p^{(\ell-k)(m-b)n(n-r)}.
\]
For determinant-one repairs (assuming the input coefficients have determinant one mod \(p^k\)), replace \(n(n-r)\) by \(n(n-r)-1\) if \(r<n\). If \(r=n\), there is only one joint repair, when it exists.

There is a useful intermediate test. Require a specified subclock with coefficient subgroup \(H_0\subseteq\langle g\rangle\) to stay *exactly* unchanged. As long as one such repair exists through \(k\), replace \(m\) by \(m/|H_0|\) in either formula. Thus preserving the whole coefficient group gives one choice, but preserving a proper subgroup subtracts only the digits of its own field descent.

## Proof

Take a compatible basis \(B_0\), determinant one when requested, with the prescribed marked columns. Every other exact basis is \(B_0 C\), where \(C\) fixes each of the first \(r\) standard basis vectors. At precision \(k\) the whole tuple of clocks agrees with the \(B_0\) tuple iff \(C\bmod p^k\) commutes with each scalar Frobenius on coefficients, equivalently iff its entries belong to \(O/p^k\). Lift that fixed matrix and right-multiply by its inverse. This changes none of the clocks or columns, and normalizes \(C\equiv I\bmod p^k\). If determinant one is required the fixed matrix lifts within the determinant-one group: correct one free column by the inverse unit determinant. The same normalization works for an exactly retained subgroup \(H_0\), with \(C\) originally over \(R^{H_0}\).

At precision \(\ell\), two normalized matrices give the same clock tuple iff their quotient (right action) is fixed by \(\langle g\rangle\) mod \(p^\ell\). So the count is the index of the marked level-\(k\) congruence group over \(O/p^\ell\) in the corresponding group over \(R^{H_0}/p^\ell\). For any unramified residue degree \(f\) the latter group's size is \(p^{(\ell-k) f n(n-r)}\): all entries in the first \(r\) columns are prescribed, and any choice in the last columns lifting the identity is invertible. Determinant one cuts the exponent by \((\ell-k)f\) when there is a free column (the determinant map is onto the congruence-unit group by scaling that column). All counted matrices lift integrally with the same constraints. For \(r=n\) the entire matrix is prescribed.

In determinant-one counting, there is no loss from using a determinant-one *basis* instead of determinant-one actions. For such an action tuple the comparison determinant is a fixed-ring unit, and if there is a free column one can divide it out by a fixed-ring change of basis. For \(r=n\) a known full frame determines both its determinant and the actions, and the appropriate existence test is determinant invariant for determinant-one actions, determinant equal to one for a determinant-one frame.

## First digit as a Frobenius difference

At each next digit \(C=I+p^jX\), \(j\ge1\), the generator coefficient changes by \(p^j(X-g(X))\) in the repaired frame. The kernel is the fixed-field matrices, on precisely the same unmarked columns. With one free column and determinant one, the last diagonal entry of \(X\) is zero, and there are \(n-1\) free off-diagonal rows. In general the trace-zero condition is one independent linear relation over both fields. Entrywise the image is trace zero for the relative finite-field trace (surjectivity of trace and rank-nullity, also in wild degree). With determinant one the single matrix trace relation is imposed as well; these assertions commute by solving one free diagonal entry last.

For \(R=W(\mathbf F_4)\), rank two with one marked column, a fixed residue-level determinant-one repair has two possible one-digit extensions, not four: the two coefficient values are the image of \(x\mapsto x-x^2\). For degree three at 2 there are four, not eight. The marked first-column model realizes the binary two-view/XOR story as an actual Frobenius difference, but no Gilbreath integer-height bound follows. A finite repair count alone also provides no common arithmetic height bound across coefficient primes.
