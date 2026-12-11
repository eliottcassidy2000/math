# Exact rank-survival shapes and their Pfaffian normalization

Continue [Euler's whole-rank spectrum for the adjacent edit](https://app.slack.com/archives/C0CR5PHT4LR/p1797028383919769). Its fixed-rank survival operator gives more than an exponent: the surviving hole configurations have an explicit limiting law and an exact normalization. This is for the canonical adjacent edit with uniform rotations. Statements about labeled hole sets use the uniform rotation lift of the physical shape quotient.

Let \(H=\{a_1<\cdots<a_k\}\subset\{0,\ldots,n-1\}\) be a hole set. At fixed \(k\) the substochastic matrix \(K_k\) is \(n^{-1}\) times \(kI\) plus the sum of clockwise moves of one hole to an unoccupied neighbor. Its largest eigenvalue is Euler's
\[
 \rho_k=\frac{k+\sin(k\pi/n)/\sin(\pi/n)}{n}.
\]
The normalized positive Perron vector is
\[
 v_k(H)=n^{-k/2}\prod_{i<j}2\sin\bigl(\pi(a_j-a_i)/n\bigr).
\]
It has \(L^2\)-norm one for counting measure on all \(k\)-sets. It is both the left and right Perron vector.

Indeed take the \(k\) unitary Fourier columns for the twisted cyclic shift, centered in angle about zero as in the spectral proof. On the exterior power, replacing one Fourier factor by its shift diagonalizes the sum of single moves. The coefficients of that wedge are the Vandermonde determinants of the \(k\) consecutive centered frequencies. Their global phase is fixed, so the displayed positive sine product is their absolute value with no varying signs. The shift is unitary with its boundary sign and its exterior infinitesimal sum is normal; thus the normalized real positive eigenvector also gives the left eigenvector. Rotating a hole set leaves this sine product unchanged, including when factors cross the cut (replace distances by their complements).

The fixed-rank graph is irreducible for \(1\le k<n\), and its positive diagonal makes it primitive. Consequently for any initial \(k\)-set \(H\), at fixed rank
\[
 \Pr_H(\text{no drop for }t\text{ edits})\sim
 \rho_k^t\,v_k(H)\,Z_{n,k},
 \qquad Z_{n,k}=\sum_{|S|=k}v_k(S),
\]
and the terminal shape under survival converges to \(v_k/Z_{n,k}\). In contrast, the Markov chain conditioned to survive far into the future (the Doob transform) has stationary law \(v_k^2\). In that formula the incoming and outgoing stationary factors are the same because of normality; it does not assert reversibility of the clockwise chain.

## Exact normalization by a finite Pfaffian

The normalizer is
\[
 Z_{n,k}=
 \begin{cases}
 \displaystyle\prod_{j=1}^{k/2}\cot\!\left(\frac{(2j-1)\pi}{2n}\right),&k\text{ even},\\[5pt]
 \displaystyle\sqrt n\prod_{j=1}^{(k-1)/2}\cot\!\left(\frac{j\pi}{n}\right),&k\text{ odd}.
 \end{cases}
\]
Here is a direct way to sum the determinants. Let \(B\) be the \(n\)-by-\(k\) matrix of the selected normalized Fourier columns, and \(E_{ab}=\operatorname{sgn}(b-a)\). For \(k\) even the sum of all ordered-row \(k\)-minors is \(\mathrm{Pf}(B^\top E B)\). Expand the power of the two-form made from all ordered pairs of rows. On any fixed even subset the coefficient is the Pfaffian of a skew matrix with ones above the diagonal, which equals one by first-row expansion. For \(k\) odd the same statement holds with a bordered matrix using the vector of column sums; equivalently add one last dummy row and column to the two-form. Taking absolute value of the minors' common phase gives \(Z_{n,k}\).

For a Fourier root \(z\) with \(z^n=-1\),
\[
 E(z^a)_{a=0}^{n-1}=\frac{1+z}{1-z}(z^a)_{a=0}^{n-1}.
\]
Thus the paired Fourier indices are exactly \(z,z^{-1}\), with magnitude \(|(1+z)/(1-z)|\). The selected positive angles are \((2j-1)\pi/n\), giving the first product. For periodic nontrivial roots with \(z^n=1\), the same identity holds up to an added constant vector. That constant vanishes when paired with any other nonconstant Fourier column. In the bordered Pfaffian the periodic constant column is paired with the extra index and contributes \(\sqrt n\), leaving paired angles \(2j\pi/n\). This gives the second product.

## Starting from full rank rather than from a fixed hole count

Let \(D_j\) denote the block of transitions dropping from \(j\) to \(j+1\) holes, on the rotation-invariant sector; one edit drops at most one rank. Starting at the empty hole set with row vector \(e_0\), the coefficient of \(\rho_k^t\) for retaining rank at least \(n-k\), \(1\le k<n-1\), is
\[
 e_0(\rho_k I-K_0)^{-1}D_0\,\cdots\,
       (\rho_k I-K_{k-1})^{-1}D_{k-1}\,v_k\ Z_{n,k}.
\]
The resolvents sum all prearrival waiting times with weight \(\rho_k^{-1}\) per edit, including the unit time of each rank drop. The fixed-rank survival formula then supplies the terminal coefficient. Lower ranks have smaller spectral radii, so their contribution is negligible at this scale. The expression is nonzero by the reachable rank drops and the positive Perron direction.

For a lazy mixture with an independent identity/rotation probability \(1-\theta\), replace \(K_j\) by \((1-\theta)I+\theta K_j\) and \(D_j\) by \(\theta D_j\); the same coefficient survives exactly because the factors of \(\theta\) cancel inside each resolvent factor. The decay rate changes to \(1-\theta+\theta\rho_k\). Neither statement compares this adjacent edit to unrestricted one-collision gates.
