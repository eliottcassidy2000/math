# A square-torus cover and spectral criterion for a Fermat prime

Let \(N=F_n=M^2+1\), \(M=2^{2^{n-1}}\), n≥1. Use the square-grid torus \(G_N\) with vertices \(\mathbb Z/N\) and signed labelled unit directions \(\pm1,\pm M\). It is the quotient of the ordinary square grid by
\[
 L_N=\{(x,y)\in\mathbb Z^2:x+My=0\bmod N\}.
\]
Identifying \((x,y)\) with \(x+iy\), the lattice is the Gaussian ideal \((1+iM)\): its generator evaluates to \(1+M^2=0\) and both have index N. Multiplication by i descends to the quarter-turn \(z\mapsto Mz\).

## All marked intermediate square covers

For every \(d\mid N\) reduce addresses modulo d. Its intermediate lattice \(L_d=\ker(x+My\bmod d)\) is an ideal because \(M^2=-1\bmod d\), and has a square basis of norm d by Euclidean division in \(\mathbb Z[i]\). Conversely any intermediate labelled quotient arises in this way. The \(+1\) direction already runs around all N vertices, so its image has some exact period \(d\mid N\), and \(+M\) is forced by the \(+1\) labels. This is equivalently the subgroup lattice of translations. Thus N is prime iff there is no proper nontrivial marked square cover. No assertion about arbitrary unmarked graph maps is needed.

If \(L_d=(u+iv)\) its shortest marked noncontractible walk has length \(|u|+|v|\). Indeed Gaussian units give these four vectors, and any nonunit multiple has Euclidean norm at least \(\sqrt{2d}\ge |u|+|v|\). The base first seam has length \(M+1\). All normalized trace moments of the adjacency below this length are exactly those of the infinite square grid: a closed walk from a root has no nonzero winding lift yet. At the first seam the excess is \(4(M+1)\), from the four winding vectors and all placements of the one short-direction step. Thus a detector using only fixed-radius neighborhoods or fixed-length return moments cannot separate a future prime rung from a composite one. This is a precise limitation of that local strategy, not of all geometry.

At \(F_5\), the [first Euler seam](README.md) is the proper ideal \((25+4i)\), since \(25+4M=641\cdot409\). Its norm is 641, and the companion norm is 6,700,417 from \(409+2556i\). The base seam is 65,537 steps, whereas this quotient's first seam is just **29** steps (four winding choices, each with \(\binom{29}{4}\) shortest walks). Nontrivial marked square covers begin here, but the local angular rule is unchanged.

In general if N is composite its least prime factor p is at most \(\sqrt N\). Some proper seam therefore has length at most \(\sqrt2 N^{1/4}\) whereas the base has length \(\asymp\sqrt N\). On the other side \(p\equiv1\bmod2^{n+2}\) for n≥2: 2 has order \(2^{n+1}\), and because \(p=1\bmod8\) the quadratic supplement makes 2 a square, so its order divides \((p-1)/2\). Every nontrivial quotient seam has length at least \(\sqrt p\), which grows even in the most favorable case. In addition, distinct Fermat numbers are coprime, so a finite bank of fixed moduli can witness only finitely many seams. Both bounds explain why a fixed geometric tile or fixed modulus cannot establish the desired all-later-rungs conclusion.

## The adjacency spectrum sees the same covers globally

For n≥2, let \(A_N\) be adjacency. Then its characteristic polynomial over \(\mathbb Q\) has the exact form
\[
 \det(XI-A_N)=(X-4)\prod_{\substack{d\mid N\\d>1}} P_d(X)^4 ,
\]
where the \(P_d\) are distinct irreducibles of degrees \(\varphi(d)/4\). There is one factor for every nontrivial square quotient, including the entire torus.

Indeed the eigenvalues are \(\lambda_k=\zeta_N^k+\zeta_N^{-k}+\zeta_N^{Mk}+\zeta_N^{-Mk}\). They coincide only when the corresponding exponent multisets coincide. Here is the elementary sparsity justification: if the least prime dividing m is p, a rational relation of fewer than p roots of order dividing m must cancel formally after identical roots are combined. Induct on m using a prime power \(q^e\parallel m\). For \(e\ge2\), grouping exponents mod q gives q independent powers over \(\mathbb Q(\zeta_{m/q})\), since the extension has degree q. For e=1 use the coprime product \(\zeta_q,\zeta_{m/q}\); the only relation on the q powers over the smaller field is their complete sum, and an empty group forces all coefficients zero. Induct within each resulting group. For \(F_n\) with n≥2 its least divisor prime is at least 17, so this applies to the difference of two four-term eigenvalues (also against \(\lambda_0=4\)). On a character of order d the stabilizer in \((\mathbb Z/d)^\times\) is precisely \(\{1,-1,M,-M\}\), with four different elements. Those characters form one transitive Galois family; consequently their distinct eigenvalues give one irreducible and each occurs four times. At \(F_5\) the three distinct factor degrees are \(160,\ 1{,}675{,}104,\ 1{,}072{,}066{,}560\). At a prime rung there is just one factor after the constant mode. Thus the global arithmetic of the spectrum detects compositeness even when all short return counts remain those of a flat grid.

## The same break from the Pythagorean leg

On Euclid parameters the Berggren branch \(C:(m,1)\mapsto(m+2,1)\) runs through \((m^2-1,2m,m^2+1)\) for all even m. Fermat sampling of this one branch selects \(m=2^{2^{n-1}}\). In any primitive triple an even leg that is a pure power of two forces the odd Euclid parameter to be 1, by coprimality in \(2uv\). Thus the **leg-restricted** view remains unique forever, even at \(F_5\). The **hypotenuse-restricted** view does not: flipping one proper Gaussian factor of the canonical point at \(F_5\) gives parameters \((20449,62264)\), while keeping the same hypotenuse. Its even leg is no longer a pure power of two. No extra path exists down the original leg; the graph of square quotients has acquired a new factor transverse to it. This is why measuring only the original dyadic leg cannot rule out a future new prime. See the [earlier valuation-band proof](../fermat_dyadic_triangle_bands_petersen_spin_20261209/README.md) for the exact allocation of dyadic valuations on multiple primitive triangles.


### The next seam is not a disguised Euler tile

At \(F_6\) the factor \(274177=516^2+89^2\) gives a seam of length 605. Neither Gaussian coordinate is a square, so this prime cannot be the norm of \((a^{D/2},2^{Ds/2})\) for any even \(D\ge4\); the Gaussian representation of a split rational prime is unique up to signs and swap. Thus a genuine later seam already uses a different shape than Euler's. This comparison is a control on the model, not a uniform prediction of a factor.

One can make the fixed-leg distinction sharper. A fixed odd leg \(\ell>1\) gives \((c-b)(c+b)=\ell^2\), and primitiveness forces those two positive factors to be coprime. Hence each partition of the prime powers of \(\ell\) into two unordered blocks gives one primitive triangle, so the count is \(2^{\omega(\ell)-1}\). The pure dyadic even leg has only one choice, while the Fermat hypotenuse gains choices with each distinct rational prime factor. A Fermat number is never a proper perfect power: a square is excluded by \(M^2+1\), and an odd power \(a^e\) makes the odd factor \(1+a+\cdots+a^{e-1}>1\) divide the power of two \(F_n-1\). Thus for a Fermat hypotenuse, uniqueness of the triangle is equivalent to primality, unlike uniqueness along the dyadic leg.

The [integer replay](replay.js) checks the covers at F5, F6 and F7 using Gaussian square bases, the bounded Euler recipe, and spectral multiplicity controls on two smaller prime and two composite tori. The all-order arguments are independent of those tests.
