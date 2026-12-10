# Canonical point marks over extension fields by support and torus evaluation

Kaczynski's Newton simplex gives explicit final point marks over a prime field. For extension fields, the surviving monomials are a union of rotated-degree regions rather than a single ordinary lower set. One can still choose exactly the minimum number of points **canonically**, by treating each coordinate support separately. Over \(\mathbb F_4\) this gives a literal axis-and-pair construction in every dimension.

In the [extension-field Smith chart](artin_extension_field_marks_rotated_digit_smith_layers_20261210.md), take \(q=p^t,\ d\ge2\), and suppose all marks of \(\mathbb F_q\)-rank at most \(d-1\) are already present with the unmarked scalar-invariant rays. The noninvariant affine monomials surviving in the mod-\(p\) annihilator have exponent vectors
\[
 \mathcal B=\left\{ b\in[0,q-1]^d:
   (q-1)\nmid\sum b_i,\quad
   D_j(b)\le q-2\ \text{for some digit rotation }j\right\}.
\]
Indeed \(d-r+1=2\) at \(r=d-1\). Positive Smith depth is exactly the presence of a grade \(s_j=1\). The formula holds over the unramified residue extension \(\mathbb F_q\); the integer point indicator rows don't change rank on such scalar extension.

## Minimum points selected independently per support

For a subset \(S\subseteq\{1,\ldots,d\}\), let \(\mathcal B_S\) be the surviving monomials with support exactly \(S\) (positive exponents in \(S\) and zero elsewhere). On the torus \((\mathbb F_q^\times)^S\), these monomials are linearly independent functions: their exponent tuples in \(\{1,\ldots,q-1\}^S\) are distinct characters of the torus and the group order is prime to \(p\). Choose the lexicographically first set of \(|\mathcal B_S|\) torus points whose evaluations form a basis for these functions, by ordinary elimination over \(\mathbb F_q\), and embed each point by zeros outside \(S\). The lexicographic order only requires a once-fixed ordering of the field elements.

Put all these sets of points together in order of support size. A monomial can evaluate nontrivially at a selected point only if its support is contained in the point's support; at equal support size this forces equality of the supports. The full evaluation matrix is thus triangular by supports, with the chosen invertible torus blocks on the diagonal. Exactly \(|\mathcal B|\) integer point marks annihilate the full mod-\(p\) defect, and they generate the integral repair by Nakayama for the finite \(p\)-primary cokernel. Fewer cannot suffice because each point has at most one-dimensional image in that mod-\(p\) quotient. This proof keeps the digit rotations in the membership test but never requires a rotated-degree Newton basis.

## The explicit four-element geometry

For \(q=4\), \(p=2\), the last-step condition is ordinary total degree at most two in at least one of the two rotations. The surviving monomials are precisely
\[
 x_i,\ x_i^2 \quad(1\le i\le d),\qquad
 x_ix_j,\ x_i^2x_j^2 \quad(1\le i<j\le d).
\]
Single-coordinate modes have both grades active and cost order 4; pair supports have one active grade and cost order 2. Thus the last-step cokernel is
\[
  (\mathbb Z/4)^{2d}\oplus(\mathbb Z/2)^{2\binom d2}.
\]
Choose \(\omega\in\mathbb F_4\setminus\{0,1\}\). The \(2d\) axis marks are \(e_i,\omega e_i\); the \(2\binom d2\) pair marks are \(e_i+e_j,\omega e_i+e_j\) for \(i<j\). Every successive diagonal block is just evaluation of \(z,z^2\) at \(z=1,\omega\), with determinant \(\omega^2-\omega\ne0\). At the 64-address chart \(d=3\) this gives the conjecturally useful-looking six axis marks plus six pair marks, now as a literal minimum integer decoder. It is a result about the affine mark lattice, not evidence by itself for a global Artin or shtuka construction.

## Direct minimum point repair from any rank

The same support-torus decoder works from any initial mark rank \(1\le r\le d-1\): replace \(\mathcal B\) by all noninvariant exponent tuples with \(E_r(b)>0\), with \(E_r\) from the rotated Smith formula. This is precisely the mod-\(p\) annihilator in the common monomial basis. The support-triangular evaluation proof uses neither the actual positive valuation nor the special shape of the last-step degree set. Thus the direct repair can jump across several carry levels with one point for each surviving mode; the same point rows generate the whole \(p\)-primary quotient, not only its mod-\(p\) image. This is a canonical pivot algorithm for arbitrary \(q,r\), complementing the explicit search-free simplex choices in small fields.
