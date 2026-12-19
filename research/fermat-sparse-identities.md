# Fermat numbers resist sparse binary identities

**PROVED.** Take \(n\ge2,\ m=2^n,\ F=1+2^m\). Consider either

* \(F=A^2+B^2\) with positive legs other than \(\{1,2^{m/2}\}\), or
* \(F=AB\) with integers \(A,B>1\).

The first witness is equivalent to compositeness here. Every prime
divisor is \(1\bmod4\) since \(-1\) is a square modulo it. Thus the
[sum-of-two-squares formula](https://mathworld.wolfram.com/SumofSquaresFunction.html)
gives \(4\tau(F)\) ordered signed representations. Each positive
unordered pair contributes eight, since \(F\) is odd and strictly
between successive squares.

Write \(u,v\) for the minimum lengths of expressions for \(A,B\)
as sums of signed powers of two with nonnegative exponents, and
\(w=u+v\). In a shortest expression all exponents are distinct
by cancellation and carrying. Then
\[
\begin{array}{ll}
 \text{second pair} & m\le w\,2^{w-1}\lfloor\log_2(w^2+1)\rfloor,\\
 \text{product} & m\le(w-1)2^{w-2}\lfloor\log_2(uv+1)\rfloor .
\end{array}                                                    \tag{1}
\]
Thus \(w\ge n-O(\log n)\), even if all digit positions are arbitrary
functions of the index. For ordinary unsigned binary weights, denoted
afresh by \(u,v,w\), we have
\[
 \text{second pair}\quad w(w-1)\ge m+2,\qquad
 \text{product}\quad uv+w\ge m+5.                              \tag{2}
\]
At \(n=33\) these conditions require at least 27 and 28 signed
terms respectively, or 92,683 and 185,362 unsigned ones.

This extends [THM-4847, Fermat prime barriers](../01-canon/theorems/THM-4847-fermat-primes-barriers-to-proving-exactly-five-the-function-field-analogue-and-why-tournament-counts-are-blind-while-three-state-counts-are-pepin.md)
from fixed polynomial identities to arbitrarily moving binary
exponents. It restricts possible witnesses. It supplies no such
witness at an unknown index, and leaves the [constructible polygon
question of THM-4801](../01-canon/theorems/THM-4801-collatz-meets-the-constructible-polygons-trunk-five-initial-segment-principle-collatz-closed-family.md)
open.

## Signed terms

**Rigidity.** For every positive integer \(D\), the polynomial
\(1+2^m X^D\) is irreducible over \(\mathbb Q\). Apply
[Capelli's binomial criterion](https://arxiv.org/pdf/2006.03787#page=1)
to its reciprocal \(X^D+2^m\). The number \(-2^m\) is negative and
its 2-adic valuation has no odd prime divisor. The exceptional form
\(-4q^4\), \(q\in\mathbb Q\), would require \(m\equiv2\bmod4\).

There are no Laurent polynomials \(P,Q\) with integer coefficients,
\(P(1)=A,\ Q(1)=B\), realizing the given witness with right side
\(1+2^m X^D\). For a product one factor would have to be a monomial,
and its coefficient would divide 1. For a sum of squares, the lowest
and highest terms cannot cancel, so both entries are polynomials and
\(D\) is even. Set \(C=2^{m/2}X^{D/2}\). In \(\mathbb Q(i)[X]\) the
factors \(1\pm iC\) are irreducible. A proper nonconstant factor of
either would give by conjugate norm a proper rational polynomial
factor of \(1+C^2\). Hence \(P+iQ\) is a constant multiple of one of
\(1\pm iC\). Its constant term is a Gaussian integer of norm one,
forcing the excluded pair at \(X=1\).

**Moving exponents.** Expand the witness after subtracting \(1+2^m\),
leaving individual signed powers separate. The number of terms is
\(T=u^2+v^2+2\) or \(uv+2\). Regard the nonzero digit positions and
the terminal \(m\) as separate variables, even for coincident values
in different entries. Hold zero digit positions fixed. The variable
count is \(w\) in the first case and \(w-1\) in the second, since
respectively one and two entries are odd.

Partition the terms into minimal nonempty zero sums and sort each
part by exponent. Each consecutive gap is at most
\(L=\lfloor\log_2(T-1)\rfloor\). Indeed if the lower block ends at
exponent \(a\) and the upper starts at \(b\), the lower block has
nonzero sum divisible by \(2^b\) and magnitude at most
\((T-1)2^a\).

Record those consecutive differences as the system \(Mz=g\) of
integer linear equations in the variables. Every rational null vector
of \(M\) has zero terminal coordinate. Otherwise scale one to an
integer vector with terminal coordinate \(D>0\). Attach \(X^d\) to
each original digit \(2^e\) using the corresponding vector entry
\(d\), with \(d=0\) for fixed digits. Within each minimal part all
terms now acquire the same power of \(X\), so every part still
vanishes. This is precisely the forbidden Laurent identity.

**Size.** The terminal column is therefore independent of all
the others taken together. Include it in a column basis of size
\(R\), set the remaining variables to zero, and select \(R\)
independent rows. The resulting nonsingular system retains the
terminal value \(m\), because a solution using the basis exists
and all solutions have that value.

Every \(k\)-rowed minor of \(M\) has magnitude at most \(2^k\).
Each row is a difference of two sums of at most two coordinate
vectors. Pad with zeros and split into two differences of single
coordinate vectors. Expanding by multilinearity gives \(2^k\)
determinants, each of magnitude at most one. Indeed a row with
at most one nonzero entry permits induction, and otherwise every
row sums to zero. Cramer's rule expanded along \(g\) now gives
\(m\le R L 2^{R-1}\), proving (1).

The proof also allows many digits generated by few scales.
Suppose every digit exponent is an integer linear combination of
\(r\ge1\) scales, with coefficients of magnitude at most \(H\ge1\).
Use those scales and \(m\) as the variables instead. The same
null-vector argument applies. In the cofactors after deleting the
terminal column the entries have magnitude at most \(4H\).
Hadamard's inequality therefore gives
\[
               m\le (r+1)L(4H\sqrt r)^r.
\]
This permits arbitrarily large scales, including an extra scale 1
for bounded offsets.

## Unsigned terms and controls

A sum of \(s\) positive powers of two, repetitions allowed, equal to
\(2^m\) and containing \(2^a\) needs \(s\ge m-a+1\). A marked
summand must participate in \(m-a\) carries among the \(s-1\) total.

For a second pair let \(A\) be odd and \(h=v_2(A-1)\).
Then \(1<A<2^{m/2}\), so \(h\le m/2-1\).
In the two squares combine symmetric cross terms and remove the
constant 1. Among the remaining
\(\binom{u+1}2+\binom{v+1}2-1\) powers is \(2^{h+1}\).
There are at least \(m/2+1\) powers, and at most \(w(w-1)/2\).

For a product let \(A\) be the smaller factor and \(h=v_2(A-1)\).
Again \(h\le m/2-1\), and \(B-1\) has the same valuation since
\(AB\equiv1\bmod 2^m\). Write \(A=1+2^h x,\ B=1+2^h y\).
The \(uv-1\) terms after removing 1 include \(2^h\), so
\(uv\ge m-h+2\). Also \(x+y\equiv0\bmod 2^h\), and the low \(h\)
bits of these odd numbers have combined weight \(h+1\) by binary
negation. Thus \(w\ge h+3\), giving (2).

The excluded pair has just two terms for every \(n\).
The power-of-two hypothesis on \(m\) is essential for (1). Take
\(z=2^t,\ t\ge2\). Outside the Fermat sequence there are both
\[
 1+z^6=(1+z^2)(1-z^2+z^4)=(1-2z^2)^2+(2z-z^3)^2
\]
with at most five and four signed terms respectively, for unbounded
\(m=6t\). At the other boundary, for \(m=2\) the irreducibility
step fails by \(1+4X^4=(1-2X+2X^2)(1+2X+2X^2)\).

The companion checker uses fixed identities and exhausts the
nonnegative circle through \(F_5\). The proof above does not depend
on this computation.

Run the [checker](../04-computation/experiments/fermat_sparse_identities.py) with Python 3.10 or later.

    python3 -B 04-computation/experiments/fermat_sparse_identities.py
    python3 -OB 04-computation/experiments/fermat_sparse_identities.py

Both modes give the same standard output, with SHA-256
`2b7e8628e69e0f85be86851222a6c18a1ba40a8c3c8286802ed3d56e07c34670`.

    F_5 circle signed=10 unsigned=18
    F_5 product signed=11 unsigned=14
    F_6 product signed=21 unsigned=28
    F_7 product signed=43 unsigned=61
    n=33 bounds (27, 28, 92683, 185362)
