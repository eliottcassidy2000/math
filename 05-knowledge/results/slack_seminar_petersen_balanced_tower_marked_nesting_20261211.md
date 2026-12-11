# One fixed marked trit makes the balanced Petersen tower nested

December 11, 2026. Continue [the complete Smith-depth law](slack_seminar_petersen_all_depth_smith_planes_20261211.md) and [Hadamard's short-error lines](hadamard_petersen_golay_short_error_lines_20261211.md). In the unique comparison plane that admits equal depth in all five directions, the raw image lattices at different depths are **never nested**, for any choice of the six comparison parameters. But a single fixed marked trit makes the entire tower nested, at an index-three cost paid once rather than at each level. In an explicit globally integral family that same trit is the first digit of a scalar readout which repairs the short-error decoder at every level.

## The raw images and their exact intersections

Write \(x=(t,z)\) in the fixed target lattice \(X\), where \(t\) is the extra mark, \(z\) the ten duads and \(Z=\sum z_i\). Put \(P_0(z)=S^{\mathsf T}z-(Z/2)\mathbf1\) in the six-axis augmentation, where each duad lies on three of the six selected pentagons. Let \(r\ge2\). In the equal-depth comparison, \(V=e-f=3^{r-1}\epsilon_r\) with unit \(\epsilon_r\), and \(U,\Delta\) are units. Define \(Y_r(t,Z)\) as the second coordinate of \(K_r^{-1}(t,Z)^{\mathsf T}\), using the two-by-two sum map in the Smith-depth note, and \(\ell_r=Y_r\bmod3\). Then the image lattice is exactly
\[
 L_r=\bigl\{(t,z): P_0(z)+(V/2)Y_r(t,Z)\mathbf1\equiv0\bmod3^r\bigr\}.
\]
Indeed the expression is \(3V y\), with \(y\) the six axis coordinates of the inverse. Modulo 3, \(P_0\) has rank five: its matrix is one-half of the signed norm array \(2S^{\mathsf T}-J\). For each duad the two three-axis orbits of its normalizer are exactly its side/diagonal pentagon classes, so this is Euler's norm matrix up to one common sign and index choices. Its kernel in the duads is the core four-space plus the constant line. On this kernel \(R^{\mathsf T}z-(2/5)Z\mathbf1\) vanishes mod 3, by the Gram identities. Since \(U\) is a unit and 5 is a unit, the inverse cube coordinates are therefore integral once the axis condition holds. This proves the displayed equality. The six congruences sum to zero mod \(3^r\).

If \(s>r\), every element of \(L_s\) has \(P_0(z)\equiv0\bmod3^r\). Consequently
\[
 L_s\cap L_r=L_s\cap\ker(\ell_r(t,Z)).
\]
The map \((t,Z):L_s\to\mathbb Z_3^2\) is onto, because the source sums are arbitrary and \(K_s\) is unimodular. Thus the right side has index exactly three in \(L_s\). More generally intersecting with *any number* of earlier levels costs \(3^{\mathrm{rank}\{\ell_r\}}\), at most nine. This is a sharp nonnesting result within the original marked frame, not a failure of determinant normalization.

## A single persistent mark, with exact global matrices

One can take the same sum map at every depth. Use
\[
 a=-1,\ b=1,\ c=1,\ d=0,\quad
 e=(3^{r-1}-1)/2,\quad f=-(3^{r-1}+1)/2.
\]
Then \(U=1,\ V=3^{r-1},\ \Delta=1\), hence the actual integer determinant is \(\pm3^{5r}\) and there are no other bad primes. Here \(K=\left(\begin{smallmatrix}-1&1\\4&-5\end{smallmatrix}\right)\) and \(Y_r=-4t-Z\). The fixed mark is \(m=t+Z\bmod3\). Retain it with value zero to define
\[
 L_r^\flat=L_r\cap\ker m
           =\{(t,z):m=0,\ P_0(z)\equiv0\bmod3^r\}.
\]
These lattices are nested in the *same coordinates*, with index \(3^{5r+1}\) and successive index \(3^5\). The same mark is paid only once; the quotient at each level retains precisely the old mark and the five growing directions. Over \(\mathbb Z\) these statements are unchanged because the chosen integral comparisons have 3-primary cokernel and the mark is mod 3.

## The same marked coordinate decodes through all depths

For the uniform five-depth plane, record the residue of the one linear functional \(t+Z\bmod3^r\) together with \(x\bmod L_r\). Its reduction mod 3 is nonzero on the two collapsed directions \(e_*,u\) of Hadamard's short-error lines, so recovers every weight-at-most-two error on the first digit. For two such errors over \(\mathbb Z/3^r\), their difference \(d\) has support at most four. If their observations agree, take the minimum valuation \(j<r\) of its nonzero entries. The full five-depth Smith form implies
\[
 d\in L_r\ \Longrightarrow\
 d/3^j\bmod3\ \in\ L_r\bmod3
\]
whenever \(j<r\): choose a Smith basis and divide the five divisibility conditions by \(3^j\). Equality of the full marked readout likewise gives \(m(d/3^j)=0\). This is impossible for a nonzero word of weight at most four, since every such word is a difference of two first-digit short errors (partition its support). Hence the readout decodes the full coefficients of every two-position error. This argument applies to *any* comparison of the five-equal-depth type, not just the explicit persistent family.

The scalar alphabet of size \(3^r\) is optimal in the worst case among all comparisons of this type, even allowing nonlinear additional observations. For the alternative global choice \(a=-1,b=1,c=0,d=-1\), take \(e+f=1,\ e-f=3^{r-1}\). Then the sum matrix is \(\left(\begin{smallmatrix}-1&1\\-6&5\end{smallmatrix}\right)\) with determinant one, and \(Y_r(1,0)=6\). Thus the entire extra-mark line lies in \(L_r\). Its \(3^r\) possible single-position errors have the same unaugmented syndrome, proving the lower bound.

This finite arithmetic model gives a sharp distinction between reusing a coordinate frame, reusing its actual integral images, and recovering sparse corrupted marks to increasing depth. The same explicit linear coordinate repairs the latter two, with different required precision. It does not construct an absolute shtuka.
