# The Beal node offsets are a multiplication clock; the overlap is a different divisor budget

This starts from [Hadamard’s four octal point counts](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md), the [Beal j-coordinate](https://github.com/eliottcassidy2000/math/blob/9fdd8d043a789a6e9cb27113a5a78e110d3c296f/research/beal-six-flag-modular-j-integral-reduction.md), and the [aliquot-20 odd multiplication table](https://github.com/eliottcassidy2000/math/blob/53a9ddc5e04d318916e0a977139abac7982d66e7/05-knowledge/results/aliquot_reflection_six_golden_rails_20261206/README.md). We compute an exact transfer to the modulo-40 clocks. The frequency budget and the Galois group are kept as separate reads.

## 1. Normalize the Riemann sphere before counting reciprocal reports

Let a be the Cayley coordinate on a projective line and let C_m be the image of the two readings
\[
 D=-\left(\frac{a-1}{a+1}\right)^2,\qquad X_m=a^m,\qquad m\ge1.
\]
The Beal joint report curve is m=4. The underlying sphere is the normalization: the D-map has degree two, with involution \(a\leftrightarrow a^{-1}\), and the X-map distinguishes that pair generically. In homogeneous coordinates the maps are defined even at \(a=0,\infty,\pm1\). In particular \(a=0,\infty\) are opposite sheets above \(D=-1\), distinguished by \(X_m=0,\infty\); \(a=1,-1\) are fixed by the sheet involution and have \(D=0,\infty\). Thus an affine formula lacking a denominator at a point is not evidence that two branches have glued. A genuine double report is a **nonfixed reciprocal pair** with \(a^{2m}=1\).

In odd characteristic not dividing m the double reports are ordinary nodes: away from ±1, D is unramified and inverting a replaces X by \(X^{-1}\); at a collision the slopes in the two X-branches are opposite and nonzero. In odd characteristic \(\ell\mid m\), write \(m=\ell^e m_0\) with \(\ell\nmid m_0\). Over a finite field, applying the \(\ell^e\)-power to the X-coordinate is a bijection between the report points for \(m_0\) and m. There are then \(m_0-1\) reciprocal double reports with contact multiplicity \(\ell^e\); at the two fixed charts \(a=\pm1\) there are unibranch singularities of orders \(2,\ell^e\). They contribute \((\ell^e-1)/2\) each to delta. One can see the latter by choosing the odd local coordinate in which the involution is sign, so D is its square and the first odd term of X has degree \(\ell^e\). The total delta remains \(m-1\), the arithmetic genus of the bidegree-\((m,2)\) image. These singularities cause no extra finite-field point correction beyond the reduced set of branches.

## 2. Exact gcd formula and the modulo-40 aliquot projection

For an odd finite field of size Q, set \(N=2m_0\), where \(m_0=m\) if the characteristic does not divide m. Label roots by exponents in \(\mathbb Z/N\); the report identifies \(j\) with \(-j\), excluding fixed exponents \(0,N/2\). Frobenius acts by **multiplication by Q in that same table**. A rational two-element report either has both branches rational (\(Qj=j\)), or Frobenius exchanges them (\(Qj=-j\)). The first loses one point relative to normalization, the second gains one. Their intersections are exactly the discarded fixed exponents. Therefore
\[
 \#C_m(\mathbb F_Q)=Q+1+\frac{\gcd(Q+1,N)-\gcd(Q-1,N)}2 .
\]
Equivalently sum, over divisors \(d>2\) of N, the exact-order contribution
\[
 \frac{\varphi(d)}2\bigl({\bf1}_{Q\equiv-1\bmod d}-{\bf1}_{Q\equiv 1\bmod d}\bigr).
\]
This is a **signed divisor reading**, not the aliquot sum of proper divisors itself. For m=4, N=8 and the Frobenius correction is −3,+1,−1,+3 at the four odd classes, recovering \(Q-2,Q+2,Q,Q+4\). The projective points at 0 and ∞ of the normalization must still be counted; the three-node correction does not take their place.

Now take m=20, so N=40. Write the correction for an address u modulo 40 as \(\Delta(u)\). The four unit cycles of tripling in the archived aliquot-20 table carry the following marked defects:
\[
\begin{array}{c|c|r}
\text{cycle of }u&\Delta\text{ in cycle order}&\text{mean}\\
(1,3,9,27)&(-19,1,1,1)&-4\\
(11,33,19,17)&(-3,-3,9,-3)&0\\
(7,21,23,29)&(3,-9,3,3)&0\\
(13,39,37,31)&(-1,19,-1,-1)&4
\end{array}
\]
The two other archived cycles include only multiples of 5, so they are not unit Frobenius addresses in characteristic prime to 40. The table is a formal modular transport law, not a claim that multiplication by 3 sends primes to primes. Negating the address negates its defect, as the reflection in the two middle columns suggests. Reduction mod 20 again misses the crucial sign: residues 1 and 21 are equal mod 20 but have defects −19 and −9. The calculation therefore uses exactly the register the archived Collatz multiplication pages had to keep.

For a general unit multiplier u on an exponent table of size N, the mean on a cycle \(u\langle3\rangle\) is computable divisor by divisor when 3 is a unit: the expected value of \({\bf1}_{x\equiv\pm1\bmod d}\) is \(1/\operatorname{ord}_d(3)\) if the corresponding sign is in the projected coset, zero otherwise. This gives the four means above without enumerating finite fields.

## 3. Why 13/20 has an aliquot decomposition but is not a node count

In the paper's scalar D-budget at 2, the fundamental interval is \(1\le u<2\), with \(a(u)=2\), \(a(2u)=1\), and \(a(4u)=1\) only when \(u<5/4\). With measure \(du/u^2\), the lower overlap contributes \(1/2\); the new overlap weighs \((2+1)/4\) times \(1-4/5\), hence \(3/20\). Hold that geometry fixed but let the top endpoint be \(L\) for \(4\le L\le8\). Then the exact budget is
\[
 \frac12+\frac34(1-4/L)=\frac54-\frac3L.
\]
Thus 13/20 is specifically L=5. In the aliquot-20 ledger it can be indexed as \((10+(1+2))/20\), leaving \(4+5=9\) of the proper-divisor total 22. Those equalities are exact, but the analytic 3 is the sum of the lower layer **orders** 2 and 1, not a consequence of the divisor function. Varying L changes the scalar overlap and changes neither the node packet nor the monodromy. This is a test of which analogies transfer, rather than an assertion that all the 20s are interchangeable.

## 4. 36 and 1728 remain separate even in the generalized family

The fixed cubic read is \(U^3=-i(a+i)/(a-i)\); its divisor has the marked pair \(a=\pm i\). For the degree-\(3m\) X-cover, rotate a by a primitive m-th root. The conjugate Kummer classes have disjoint two-point supports except that, when m is even, a half-turn reverses numerator and denominator. Consequently there are \(r=m/\gcd(m,2)\) independent cubic directions. Over algebraically closed characteristic zero the normal closure group is \(C_3^r\rtimes C_m\), of order \(m3^r\). One can lift rotation by cycling the chosen cubic roots; at the even wrap, use the explicit rule \(v\mapsto-1/v\) because the corresponding rational functions multiply to −1. The lift then has order m. Taking the reciprocal quotient \(X_m+X_m^{-1}\) adds the mirror and gives \(C_3^r\rtimes D_m\) of order \(2m3^r\), with \(D_m\) the group of order \(2m\). The same cubic normal carrier has genus \(1+3^{r-1}(2r-3)\) by its \(2r\) simple Kummer branch points of index three. In the original case m=4 these numbers are 36,72 and genus four, in agreement with [Euler’s normal-closure calculation](https://github.com/eliottcassidy2000/math/blob/ed9d52daf2ad1d8d7137b82aed287cb1969ac4ac/research/beal-degree24-galois-closure-genus-four.md).

In all these examples the **same** D-map remains \(1-j/1728\) in the Legendre coordinate. Thus \(1728=12^3\) is fixed by the j-normalization, while 36 is the m=4 specialization \(4\cdot3^2\) of a variable group order. The joint cover provides an exact dictionary but rejects the stronger conjecture that a common integer factor equates those two readings.

Archive transfers: the [marked Riemann-sphere triangle charts](https://github.com/eliottcassidy2000/math/commit/8b64c968f423a3b237d78dce1e41edd9beb2ae1f) separate the projective chart from its affine endpoints; the [signed Collatz multiplication-table seam](https://github.com/eliottcassidy2000/math/commit/a8c84f40d02c63ef5a43045e4b8b61f3674789e6) keeps the mark that a product quotient erases; the [aliquot 20 and its six golden rails](https://github.com/eliottcassidy2000/math/commit/53a9ddc5e04d318916e0a977139abac7982e) supplies the actual four unit cycles in the calculation here. None of these statements transfers the imported spectral-height estimate.
