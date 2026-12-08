# Independent abc attempt: marked arithmetic triangles

The user-supplied statements_only.tar.gz (SHA-256 8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796) contains 41 Lean source files. In each, the theorem named statement ends in sorry. The archive states proposed constants and conclusions, including three separate rational, field, and relative abc files. It does not certify them or supply the announced definition. See [Alpöge's announcement](https://x.com/__alpoge__/status/2130080183470411888) and the [author's archive](https://alpo.ge/statements_only.tar.gz). The work below is independent, not an attribution or claimed reconstruction.

## Exact quotient over the integers

For \(a+b=c\) pairwise-coprime positive integers write \(r_x=\operatorname{rad}(x)\), \(e_x=x/r_x\), \(R=r_ar_br_c\), and \(E=e_ae_be_c=abc/R\). An admissible reading is \((A,B,C)\in\mathbb Z^3\) with \(A+B=C\) and \(e_a\mid A,e_b\mid B,e_c\mid C\). It can lose at most one power of a bad prime. The three normalized readings are \(s_a=A/a,s_b=B/b,s_c=C/c\); changing all three by the same integer is changing the reference. Write \(W=aB-bA\). The oriented pair readings are
\[
 (s_b-s_a,\ s_c-s_a,\ s_b-s_c)=\frac{W}{abc}(c,b,a).
\]

**Exact lattice theorem.** The image of \(W\) is \(E\mathbb Z\), and the kernel consists precisely of changes of reference. The factors \(e_ae_b\) divide \(W\) by construction, while \(W=aC-cA\) gives \(e_c\mid W\). Conversely solve \(r_av-r_bu=e_c k\) by Bézout, put \(A=e_au,B=e_bv,C=A+B\), and use \(aC=W+cA\) and \(\gcd(a,e_c)=1\). If \(W=0\), the common slope has denominator dividing all \(r_i\), so it is an integer.

The minimum nonzero diameter is **exactly \(c/R\)**; integer abc asks for \(O_\epsilon(R^\epsilon)\) for that diameter. Existence of a primitive reading is unconditional; smallness is the unresolved step. The unweighted orientation at \(W>0\) is always transitive, with \(s_a<s_c<s_b\). Even keeping the labelled prime partition does not fix the metric: \(1+2=3\) and \(1+8=9\) have the same partition and orientation but diameters \(1/2\) and \(3/2\). The marked pair distances, in a common reference, carry what bare orientation does not.

## Where a real auxiliary construction would enter

Over characteristic-zero polynomials the actual derivative supplies a nonzero admissible \(W\) for a nonconstant coprime triple. Nonvanishing follows from differentiating \(a/b\); \(\deg W\le\deg a+\deg b-1\) and \(E\mid W\) give Mason–Stothers, after placing the highest degree on the right. This is a model for the missing step, not a proof in mixed characteristic. Two tempting transfers fail:

* A single integer-valued \(D\) that is additive on every primitive triple must satisfy \(D(n+1)=D(n)+D(1)\). Thus \(D(n)=nD(1)\) and all relays see \(W=0\). Nontrivial readings must depend on context or use a quantitatively controlled additivity defect.
* Even if chosen separately for every triple, integer weights in \(D_w(x)=x\sum_{p\mid x}v_p(x)w_p/p\) cannot always give a primitive reading. For \(1+2^{2^k}=F_k\), the reference \(D_w(1)=0\) forces \(W=D_w(2^{2^k})=2^{2^k-1}2^k w_2\). The primitive modulus \(E\) has 2-adic valuation \(2^k-1\) because \(F_k\) is odd. Thus any nonzero admissible integer-weight reading has \(W/E\) divisible by \(2^k\), with no assumption on Fermat primality. The loss is unbounded before any archimedean estimate is attempted. Rational weights would need a separate denominator ledger.

A real elliptic-curve check: if \(p\mid a\), \(j=v_p(a)>0\) and \(W=E\), the \(b,c\) slope gap has valuation \(j-1\); the other two have valuation \(-1\). Cyclically permute labels for the other legs. The Frey curve \(y^2=X(X-a)(X+b)\) has discriminant \(16(abc)^2\), and \(c_4=16(a^2+ab+b^2)\) is a unit at each bad odd prime. Hence the close gap recovers \(v_p(\Delta_{\min})=2+2v_p(s_b-s_c)\) at an odd prime on the \(a\)-leg. See [Darmon–Diamond–Taylor, The Frey curve](https://people.math.wisc.edu/~nboston/ddt.pdf#page=58). This matches actual multiplicities, not just a count of bad primes.

## Higher rank

For nonzero signed integers \(a_i\) with \(\sum a_i=0\), let \(r_i=\operatorname{rad}(|a_i|)\). Take the lattice \(s_i\in r_i^{-1}\mathbb Z\) with \(\sum a_i s_i=0\), and project orthogonally off the shared constant direction. If \(\gcd(a_i/r_i)=\gcd(r_i)=1\), the covolume in the resulting \((m-2)\)-plane is
\[
 \frac{\|(a_i)\|_2}{\sqrt m\prod_i r_i}.
\]
The ambient covolume is \(1/\prod r_i\); adjacent level hyperplanes of the primitive integer functional are distance \(1/\|(a_i)\|_2\); the primitive common-reference vector has length \(\sqrt m\). For \(m=3\) this is the norm of the one primitive projected generator. For \(m>3\) the determinant controls a product of widths, not the individual widths or a useful direction. For instance a relation formed by the disjoint pairs \(a,-a,b,-b\) has an independent reading constant on each opposite pair. A short direction could just be recording a vanishing subsum. An extension to the subspace theorem or Vojta would need a transversality argument beyond this formula.
