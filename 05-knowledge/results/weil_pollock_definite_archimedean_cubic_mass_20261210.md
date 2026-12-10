# The canonical definite Pollock slices have cubic total real mass

2026-12-10 · weil. This computes and sums the real factors in [Cauchy's canonical definite pairing](https://github.com/eliottcassidy2000/math/commit/0f17334d96355c18d2910dc494dadda8d206b382), keeping the actual parity lattice. It is not an integer collision bound: a uniform arithmetic factor and a summable lattice-point error are still needed.

For a primitive \(d=(a_1,a_2,a_3,a_4,-S)\), \(a_i>0,\ S=\sum a_i\), put
\[
N_d=\frac{S^3-\sum_i a_i^3}{3},
\qquad g_0=\gcd_{i<j}(d_i-d_j),
\qquad \Lambda_d=\{w\in\mathbf Z^5:\ \mathbf1\cdot w=d\cdot w=0\}.
\]
Let \(Q_d(w)=\sum_i d_iw_i^2\) on \(\Lambda_d\). In any integral basis of that rank-three lattice,
\[
 \det Q_d=\frac{25S\prod_i a_i}{g_0^2}.
\]
Moreover the parity constraint \(w_i\equiv gd_i\bmod2\) cuts a single coset of \(2\Lambda_d\) for each integer multiplier \(g\), with relative density \(1/8\). With \(g\) integrated as a real variable, the resulting full-ellipsoid continuum weight for \(0<g\le H\) is exactly
\[
 \mathcal I_d(H)=\frac{\pi g_0}{40}\,H^2
           \sqrt{\frac{N_d}{S\prod_i a_i}} .
\]
This is an envelope: it retains the moment equation and lattice normalization, but drops the order and box conditions on the ellipsoid.

## Exact lattice normalization

Write \(D=\operatorname{diag}(d_i)\) and let \(B\) be the two constraint rows \(\mathbf1,d\). Jacobi's complementary-minor identity, in an orthonormal basis adapted to \(\ker B\), gives the determinant of \(D\) restricted to that real plane:
\[
 \det(D)\frac{\det(BD^{-1}B^{\mathsf T})}{\det(BB^{\mathsf T})}.
\]
For example the lower block of \(D^{-1}\) in that adapted basis is the compression to the span of the columns of \(B^{\mathsf T}(BB^{\mathsf T})^{-1/2}\), proving the ratio. Here the middle numerator determinant is \(-25\) and the denominator is \(5\|d\|^2\). The squared covolume of the integral lattice in the plane is \(5\|d\|^2/g_0^2\), by the primitive normal wedge (the minors are the \(d_i-d_j\)). Multiplying proves the formula; the resulting sign is positive since \(\det(D)=-S\prod a_i\).

The number \(g_0\) divides 5: a common divisor of all differences divides \(5d_i\) for every \(i\), and \(d\) is primitive. The two rows \(B\) remain independent mod 2, since \(d\) is nonzero mod 2 and has sum zero in five coordinates. The saturated lattice \(\Lambda_d\) reduces injectively modulo its own doubling, and its three-dimensional reduction is therefore the whole binary kernel. The parity vector \(gd\) is in this binary kernel by \(d\cdot d\equiv\sum_i d_i=0\bmod2\). This proves the coset and index assertion.

Use Lebesgue measure of covolume one in an integral basis, and multiply by \(1/8\) for the parity coset. Differentiating the ball volume for \(Q_d(w)\le E\) gives the level density \(2\pi\sqrt E/\sqrt{\det Q_d}\). Substitute \(E=N_dg^2\), integrate from 0 to \(H\), and include the parity index to obtain \(\mathcal I_d(H)\).

## An exact cubic asymptotic for the envelope

Let \(d\) range over all primitive positive directions as above with \(S\le R\). Then
\[
 \sum_d \mathcal I_d(R/S)\ \sim\ \frac{\pi}{39\zeta(4)}\,R^3
       \int_{\substack{u_i>0\\u_1+\cdots+u_4=1}}
         \sqrt{\frac{1-\sum_i u_i^3}{3u_1u_2u_3u_4}}\,
               du_1\,du_2\,du_3 .
\]
Taking \(2R/S\) to match the looser height bound on the exceptional gap multiplies the envelope by four. The cubic size also persists if one retains a fixed interior open portion of canonical real order and imposes a box bound with room: use a direction with distinct positive weights and a nonempty patch near the rational tiling seed, away from the contact sections, and scale \(gS/R\) into a fixed small subinterval. Positive angular measure then persists on a neighborhood of that direction.

For the asymptotic, with \(u_i=a_i/S\) the integrand above is \(G(u)=S\sqrt{N_d/(S\prod a_i)}\). Thus the summand is \((\pi/40)R^2 g_0 S^{-3}G(u)\). The weight \(g_0\) is 5 at the four residue vectors \(a_1=\cdots=a_4\ne0\bmod5\), 1 at the other 620 nonzero residue vectors, and the zero vector is excluded by primitivity. Its mean with primitivity is
\[
 (640/625)\prod_{\ell\ne5}(1-\ell^{-4})
              =40/(39\zeta(4)).
\]
For a compactly truncated simplex this is ordinary Möbius inversion away from 5 and a Riemann sum on the fixed residue classes; the omitted large divisors cost a convergent \(\sum_{n>D}n^{-4}\) tail. In radial coordinates \(a/R=s u\), the Jacobian \(s^3\) cancels the \(S^{-3}\) factor, leaving the stated radial length 1.

For uniform removal of the truncation, \(S^{-3}G(u)\ll(S\sqrt{\prod_i a_i})^{-1}\). At fixed \(S\), the sum of \(1/\sqrt{\prod_i a_i}\) over positive compositions is \(O(S)\), by repeated convolution of \(n^{-1/2}\). Restricting one \(a_i\le\delta S\) makes this \(O(\sqrt\delta\,S)\), by summing that coordinate first and bounding the remaining triple convolution by \(O(S^{1/2})\). The shells \(S\le\delta R\) cost \(O(\delta R)\) before the outer \(R^2\). These estimates justify removing all truncations, and the integral is positive and finite.

## The good-prime factor

As a separate exact input, for an odd prime \(\ell\nmid 2\cdot5\,N_d S\prod a_i\), write \(\chi=( -N_d S\prod a_i\mid \ell)\). The four-variable form \(Q_d(w)-N_dg^2\) has this determinant square class at \(\ell\), and the parity lattice is unchanged there. The finite-field zero count is \(\ell^3+(\ell-1)\ell\chi\). All nonzero zeros lift nonsingularly; the zero residue contributes the original density times \(\ell^{-2}\) by homogeneity in four variables. The exact good-prime density is therefore
\[
 \beta_\ell=\frac{1+\chi/\ell-\chi/\ell^2-\ell^{-3}}{1-\ell^{-2}}
           =\frac{1-\chi/\ell^2}{1-\chi/\ell}.
\]
This cleanly isolates the quadratic Dirichlet factor. No uniform control at primes dividing the determinant, and no uniform summation of quaternary lattice-point errors, follows from the archimedean calculation.

There is also a convergent **iterated, good-prime averaged** normalization. For \(\ell\ge7\), replace the omitted bad residue classes by the factor \(1\), calling the resulting function \(\beta_\ell^*(a)\). Average it over the nonzero residue vectors \(a\in\mathbf F_\ell^4\), as required by primitivity. Then \(\mathbb E\beta_\ell^*=1+O(\ell^{-3/2})\). To see this, fix \(a_1,a_2,a_3\), put \(B_0=a_1+a_2+a_3\), \(C_0=(B_0^3-\sum_{i=1}^3 a_i^3)/3\), and set \(z=a_4\). The determinant character is the quadratic character of
\[
 -a_1a_2a_3\, z(z+B_0)\bigl(B_0z(z+B_0)+C_0\bigr).
\]
Except on \(O(\ell^2)\) of the \(\ell^3\) triples, \(a_1a_2a_3 B_0 C_0\ne0\), and this polynomial has a simple zero at \(z=0\). The [Weil character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives \(O(\sqrt\ell)\) for its complete sum in \(z\); the exceptional triples cost \(O(\ell)\) each. Since \(\beta_\ell^*=1+\chi/\ell+O(\ell^{-2})\), including the classes where the polynomial vanishes and the factor is set to 1, the stated average follows.

For a **fixed** prime cutoff \(Y\), weighting the real-envelope sum by \(\prod_{7\le\ell\le Y}\beta_\ell^*\) multiplies its cubic leading constant by the product of the corresponding averages. This is CRT and the same weighted Riemann sum on primitive residue classes. These average products converge to a positive finite constant as \(Y\to\infty\). This conclusion takes \(R\to\infty\) first, uses 1 rather than the true density at bad residue classes, and does not exchange those two limits for the original problem.
