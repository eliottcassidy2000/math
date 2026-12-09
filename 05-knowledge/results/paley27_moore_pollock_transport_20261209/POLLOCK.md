# Pollock between triangular and square fillings: a Moore pairing constraint

This is the arithmetic read of the [Paley 27 / Hoffman–Singleton chart](README.md). It starts from [adaptive Pollock centers](../pollock_adaptive_centers_20261203/README.md), [common-center five/seven term completions and solid axes](../pollock_moore_solid_axes_20261209/README.md), and the [eight-term all-height construction](../pollock_octahedral_universal_eight_20261209/README.md). [Pollock](https://doi.org/10.1098/rspl.1843.0223) and [Brady](https://arxiv.org/abs/1509.04316) supply the historical and asymptotic boundaries. The new facts are an exact mod-27 shear, a sharp shared-center obstruction from a Moore pentad, and a quantitative repair of that obstruction. They are not a solution of the unrestricted conjectures.

## 1. Why this is between the polygonal and simplex axes

Keep dimension and number of sides separate. The quadratic polygonal axis is
\[
 P_r(n)=n+(r-2)\binom n2 .
\]
Summing layers in \(n\) gives a cubic; the triangular layers are the tetrahedral simplex \(S_3(n)=\binom{n+2}{3}\). The octahedral stack instead has centered-square layers \(1+2r(r+1)\), summed for \(0\le r<n\), giving \(O(n)=(2n^3+n)/3\). These are different cells at cubic degree. At degree two the triangular, square and hexagonal regular tilings arise from the zero-curvature rule \((p-2)(q-2)=4\); positive curvature gives the five Platonic \((p,q)\) pairs. This is the literal geometry of the earlier 3-to-5 analogy, not a deduction that the simplex and octahedral budgets agree.

For any pair \(x+y=s\) and \(d=x-y\), the exact octahedral read is
\[
 O(x)+O(y)=\frac{s^3+3sd^2+2s}{6}.
\]
For odd \(s=2m+1\), set \(x=m-j,y=m+1+j\). Once the baseline \(D(s)=(s^3+5s)/6\) is removed, the correction is \(4s\,T_j\). At even \(s=2m\), set \(x=m-j,y=m+j\); above \(2O(m)\) it is \(4m\,j^2\). Thus the **same cubic law** reads triangular or square correction depending on the paired center. Three odd-center pairs and one singleton are the seven-term geometry: the six noncollinear closures of the Paley edge are paired by \(\rho\), and the collinear closure is the singled-out port. The HS triangle can literally implement that pairing. The existing Gauss three-triangular completion applies once the appropriate residual is positive, integral, and short enough; graph geometry alone does not select the singleton at every absolute target.

## 2. Two matching charts leave one mode; the third changes the quadratic form

Use any pentad of the six-pin Hoffman–Singleton chart, so the five perfect matchings partition the edges of \(K_6\). Let \(x_i\) be the six intended Pollock indices, and put \(z_i=x_i-s/2\) for a chosen common center sum \(s\). A matching observes the three errors \(z_i+z_j\) on its pairs. For two distinct matchings their union is a hexagon. The kernel of the six paired observations is exactly the alternating vector on that hexagon. Its two parity triples are the two independent triples of the Paley hexagon, and pin phases must be transported, not forgotten.

Every other matching of the same pentad crosses that split in **exactly one** pair. Indeed the two initial matchings already used six of the nine cross pairs. Each of the remaining three matchings needs an odd positive number of cross pairs, so each uses precisely one. If the first two charts have exact pair sums \(s\), the indices are \(s/2+t\) on one triple and \(s/2-t\) on the other. The third chart has sums
\[
 \boxed{s,\ s+2t,\ s-2t.}
\]
For integer indices and odd \(s\), the latter two are even and unequal to \(s\). So the two odd triangular charts force two **square-type** pairs in every third chart. To transport the witness, retain just the alternating port \(t\); recenter those two pairs at \(s\pm2t\) rather than demand all three charts see the same odd center. This combines the two methods in one exact read, with no change to the original six indices.

There is a sharp stability version. The first two matchings give the signless Laplacian of \(C_6\), whose smallest nonzero eigenvalue is 1. Thus writing \(z=t\mathbf{alt}+e\) with \(e\perp\mathbf{alt}\), one has
\[
 \|e\|^2\le \sum_{\{i,j\}\in M_1\cup M_2}(z_i+z_j)^2 .
\]
The third predicted sums retain the one alternating coordinate; every individual error from that prediction is at most \(\sqrt2\,\|e\|\). For any three matchings the union is the complement of the hexagon formed by their two unused matchings, hence a triangular prism. Its signless Laplacian has eigenvalues \(6,4,3,3,1,1\). Therefore the total squared pair defect across all three is at least \(\sum_i z_i^2\), with optimal real constant 1. For odd \(s\) and integer indices this total is an integer at least 2, and 2 is sharp: use \(z_i=\pm 1/2\) alternating on the first hexagon, so the third observation has errors \(0,1,-1\). This is a numerical lower bound on any attempted **shared** center, not a lower bound on unrestricted representation by Pollock summands.

## 3. The octahedral singleton really shears the Paley 27 chart

At the power-of-three center \(s=3^k\), a convenient singleton is \(u=3v\):
\[
 O(3v)=v+18v^3,\qquad O(3v)\equiv19v\pmod{27}.
\]
For ternary digits \(v=a+3b+9c\), this is \((a,b,c)\mapsto(a,b,c+2a)\). In the explicit Paley basis \((\alpha^2,L\alpha^2,L^2\alpha^2)\) from the main note this is exactly
\[
 U=I+2L^2=I+2(F-I)^2 .
\]
The leading digit stays in place; the highest digit supplies the carry needed to switch direction. The operator commutes with Frobenius and has order 3, but fixes **nine** sites rather than Frobenius's three. It is not a Paley automorphism. In monomial basis it sends \(c+b\alpha+a\alpha^2\mapsto(c+a)+b\alpha+a\alpha^2\). The four projective directions at \(a=0\) are fixed. At \(a=1\) the three sign lists indexed by \(c=0,1,2\), for \(b=0,1,2\), are \((+,-,+),(+,+,-),(+,+,-)\). This follows by taking the determinant of the multiplication-by-\(c+b\alpha+a\alpha^2\) matrix with columns \((c,b,a),(a,c+a,b),(b,a+b,c+a)\). Therefore its rotation reverses exactly two of the three projective directions in each list, six of thirteen in all, and **162 of the 351** named tournament arcs. This is a concrete prediction from the Pollock residue: an invisible lower-digit operation is a large but exactly measured orientation change. The generated linear carry and Frobenius group is \(C_3\times C_3\), since both have order three, commute, and no nontrivial Frobenius power has the carry's nine fixed points.

On the number-theoretic side \(v+18v^3\) is a permutation modulo every \(3^k\) (unit derivative and induction on the next digit), and permutes modulo 4 by direct check, hence modulo \(4s\). With \(1\le v\le s/9\) and \(s=3^k\ge27\), its image supplies exactly \(s/9\) residues for the seven-term chart. More precisely put \(B_s=3D(s)\), and include the offset \(B_s\) in the chosen residues. **Every** integer in \([0.6s^3,0.9s^3]\) in those classes is seven-octahedral: the unique allowed singleton is \(3v\le s/3\), so \((N-B_s-O(3v))/(4s)\) is nonnegative and less than \(T_m\). Gauss then gives three offsets \(j<m\), making all six paired indices positive. This exactly fills \(1/36\) of the modulus classes across the common band at each ternary scale. For \(s=27\), even beyond that conservative band, the \(v=1\) port gives \(9928+108R\) for all \(0\le R\le90\). The mod-27 shear controls a named part of the same short-port selector; it does not fill its other classes, or turn a spectral match into an unrestricted Pollock proof.
