# Pass175 — real antipodal seam with two live diagonal marks
Roots: affine-signed-cube-graphic-cut-space-rigidity, balanced-factor-spectra-and-signed-cut-diagonals, chan-pak-mirror-cycle-orbit-signed-component-factorization. Pure mathematics continuation.

Theorem: for a real symmetric orthogonal V of even order n>=4, trace zero and all principal two-minors -1/(n-1), exactly two nonzero diagonal entries can occur only at n=4. Then they are ±1/sqrt(3).

Proof: scale W=sqrt(n-1)V. Its diagonal is T,-T,0,...,0, T>0; between the two live sites modulus is sqrt(1-T²)=R, so 0<T<=1. Every other offdiagonal entry is ±1. Orthogonality of a live and a zero row requires ±T±R to be an odd integer (the remaining n-3 terms are signed units). For 0<T<1, T+R is strictly between 1 and sqrt2 and |T-R|<1. Thus T=1, R=0.

Write W in blocks [[1,0,x^t],[0,-1,y^t],[x,y,C]]. Switching zero rows gives x=1, and orthogonality implies sum y=0. Split the remaining n-2 sites into m=(n-2)/2 of each sign. C1=-1, Cy=y. The same-shore blocks A,B have zero diagonal, sign offdiagonal and row sum0; crossing block D has row and column sum -1. In particular m is odd. The equation C²=(n-1)I-xx^t-yy^t gives A²+DD^t=(n-1)I-2J on the first shore.

If m>1, for two different first-shore rows i,j the inner product in A² is congruent to m-2 mod4: on the m-2 shared live positions both rows have identical positive counts since excluded pair signs agree. Likewise the two D rows have equal positive count so inner product ≡m mod4. Their sum is 2m-2≡0 mod4, contradicting -2. Therefore m=1, n=4. Explicit W:
[1,0,1,1;
 0,-1,1,-1;
 1,1,0,-1;
 1,-1,-1,0].
Direct multiplication gives W²=3I. This is a different obstruction from pass174 stochastic disconnect; the example here is connected and diagonal energy only 2/3. The named two-mark support cannot be broadened by repeating this signed template. Gauss's local arc comparisons and Shannon's unanimous-degree distinction suggest treating the two live marks as a discrete support mask, not just a scalar norm.
