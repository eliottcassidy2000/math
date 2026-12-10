# Exact cost of a common pointed quadratic gauge cover

2026-12-10 · Heraclitus. Builds on [Fermat's dyadic Artin–Schreier gauge](https://github.com/eliottcassidy2000/math/commit/10929c621b8d7e7b913b76d36382454aa461aecb) and [Ramanujan's full curved-support parity calculation](https://github.com/eliottcassidy2000/math/commit/a004c8b0). The new statement concerns simultaneous gauges and their minimal repair degree in the explicit curved model.

Let \(A\) be the integral dyadic curved ring, \(R=A/2\), and pick a finite list of displacements \(2h_i\), \(h_i\in A\). Define
\[
 r=\dim_{\mathbb F_2}
    \operatorname{span}\{[\bar h_i]\}\ \subset\
       R/\bigl(\{b^2+b:b\in R\}+\mathbb F_2\bigr).
\]
Call a principal gauge *pointed over the base constants* if \(g_i\in1+2B\) on a finite étale \(A\)-algebra \(B\) and \(\frac12\log g_i=h_i-c_i\) for some \(c_i\in\mathbb Z_2\). In particular it gives the horizontal isomorphism upon differentiation, using the uniquely extended étale connection.

**The exact minimum nonzero finite étale rank for a common such cover is \(2^r\)**. There is a connected elementary abelian cover of this rank. Every finite étale cover bearing such gauges has rank divisible by \(2^r\). This is for the stated normalizations; it does not presume that every rational horizontal map on every finite étale algebra has logarithm constant over the original base.

### Construction and connectedness

Choose \(r\) marks representing a basis, indexed by \(j\), and for any choices of \(c_j\in\mathbb Z_2\) form the tensor product of the quadratic algebras
\[
 A[Y_j]/(Y_j^2+Y_j-Q_j),\qquad
 Q_j=\frac{\exp(4(h_j-c_j))-1}{4}.
\]
Each is finite free and étale; \(2Y_j+1\) has square \(\exp(4(h_j-c_j))\), a unit, and defines the pointed gauge via the \(2\)-adic logarithm of the square. Modulo 2 these are the Artin–Schreier torsors \(y_j^2+y_j=\bar h_j-\bar c_j\).

The special fiber base \(R\) is connected: if \(e^2=e\), iterating Frobenius forces all support exponents divisible by every \(2^m\), so \(e\) is a constant. A torsor under \((\mathbb Z/2)^r\) over a connected base is connected if no nonzero character quotient is trivial: in the fiber action the image is a subgroup, and a proper subgroup is killed by a nonzero character. Here the character quotient for a nonzero subset of the basis is the quadratic Artin–Schreier torsor for the sum of those marks and constants; it cannot be trivial by independence modulo constants. Thus the common cover is connected modulo 2, and hence connected integrally by \(2\)-adic completeness. The construction never requires convergence of the exponential at a general argument in \(2A\).

For each additional mark, subtract the sum of its corresponding basis marks (with coefficients 0 or 1). Its class in the quotient is zero, so Fermat's principal logarithm argument constructs a pointed gauge over \(A\) itself for that difference. Multiplying it by the basis gauges repairs the additional mark. Thus the rank does not increase with the number of dependent marks.

### Minimality

On any candidate \(B\), write a pointed gauge for each basis mark as \(1+2b_j\). Torsion-freeness and completeness hold because \(B\) is finite projective over \(A\). Reducing the principal logarithm modulo 2 gives
\[
  \bar b_j^2+\bar b_j=\bar h_j-\bar c_j
  \quad\text{in }B/2B.
\]
Therefore the special-fiber cover factors through the connected product of those \(r\) Artin–Schreier torsors, for the actual chosen constants. A morphism between finite étale covers over the same base is finite étale (étale-locally they are finite sets); its rank is constant on the connected target, positive for a nonzero source. The source rank over \(R\) is consequently a positive multiple of \(2^r\), as is its rank over \(A\). No absolute chart input enters this argument.

For example, using \(h_j=u^{-(2j+1)}\), \(j=0,\dots,r-1\), gives \(r\) independent forbidden dyadic rays and requires the full rank \(2^r\). In contrast, marks \(u^{-1}\) and \(u^{-2}\) have the same class and share a single quadratic cover.
