# Finite Hankel replay of the Gaussian Dirichlet zero atlas

Euler's half-step sampling of the [Gaussian ordinate readout](dirichlet_zero_abscissa_gaussian_parabola_ordinate_readout_20261210.md) gives a finite list of poles at each integer ordinate center. One need not perform analytic continuation of the sample generating function to approximate that list. Finite Hankel matrices recover the growing modes, with **one error scale per mode** even when amplitudes have very different growth rates.

Fix an integer center \(\tau\) and \(\eta=1\); sample at \(u=j/2\) as in the seminar. The unconditional decomposition has the form
\[
 s_j=\mathcal G_{1,\tau}(j/2)=\sum_{\ell=1}^m a_\ell \lambda_\ell^j+r_j,
 \qquad |r_j|\le C,\quad |\lambda_\ell|>1,
 \quad \lambda_\ell=e^{(w_\ell+w_\ell^2/2)/2},\quad w_\ell=\rho_\ell-i\tau .
\]
The list is finite. It has distinct \(\lambda_\ell\): positive score forces \(|\operatorname{Im}w_\ell|<\sqrt3\); hence the transformed imaginary parts after dividing by 2 lie in \((-\sqrt3,\sqrt3)\), narrower than a \(2\pi\) aliasing period, and the quadratic map is injective on \(\Re w>0\). Every zero with real part \(\ge1/2\) is included for its nearest integer center. The bounded remainder includes all nonpositive-score terms, the arithmetic remainder, and any independent bounded absolute input approximation. The assertions below work for any sequence of this finite-form type.

## Find the number of modes

Take a matrix size \(M\ge m\), for example any upper bound on the number of zeros in the bounded ordinate neighborhood. Let \(H_n=(s_{n+i+j})_{0\le i,j<M}\). Its leading matrix is
\[
 V\,\operatorname{diag}(a_\ell\lambda_\ell^n)\,V^{\mathsf T},\qquad
 V_{i\ell}=\lambda_\ell^i,
\]
and the remainder has operator norm \(O_M(1)\). A thin QR factorization of the full-column-rank Vandermonde \(V=QR\) shows that its \(m\)-th singular value is at least
\(\sigma_{\min}(R)^2\min_\ell |a_\ell\lambda_\ell^n|\). Indeed \(Q\) is an isometry and \(Q^{\mathsf T}\) is a coisometry, so the nonzero singular values are those of \(R\operatorname{diag}(a_\ell\lambda_\ell^n)R^{\mathsf T}\). All remaining singular values of the observed matrix are \(O_M(1)\). Thus the number of singular values exceeding \(n\) eventually equals \(m\), even when the different modes have very unequal magnitudes.

## Recover each root at its own exponential rate

Once \(m\) is known, use the \(m\times m\) leading corner of the Hankel matrix and solve for the monic degree-\(m\) recurrence polynomial \(P_n\):
\[
 \sum_{j=0}^m c_{n,j}s_{n+i+j}=0\quad(0\le i<m),\qquad c_{n,m}=1,\qquad
 P_n(z)=\sum_{j=0}^m c_{n,j}z^j.
\]
The leading block is eventually invertible by the bound above. If \(P(z)=\prod_\ell(z-\lambda_\ell)\), its coefficient vector solves the same equations for the unperturbed values. In the perturbed equations its residual is \(O(1)\), because the coefficients of \(P\) are fixed and the sample errors bounded. The inverse Hankel bound therefore gives convergence \(P_n\to P\), so in particular the \(c_{n,j}\) stay bounded.

Substituting the actual exponential decomposition into the equations yields
\[
 V\big(a_\ell\lambda_\ell^n P_n(\lambda_\ell)\big)_{\ell=1}^m=O(1)
\]
with the square Vandermonde \(V\). Hence \(P_n(\lambda_\ell)=O(|\lambda_\ell|^{-n})\) **separately for each \(\ell\)**. All roots of \(P\) are simple; for large \(n\) there is precisely one root \(\widehat\lambda_{\ell,n}\) in a fixed disjoint disk around \(\lambda_\ell\), and the other factors of \(P_n(\lambda_\ell)\) are bounded away from zero. It follows that
\[
 |\widehat\lambda_{\ell,n}-\lambda_\ell|=O(|\lambda_\ell|^{-n}).
\]
The constants may be poor for near-colliding zeros, but no lower separation hypothesis was used.

## Recover residues without contaminating a smaller mode by a larger one

Solve the observed \(m\)-sample Vandermonde system with the recovered \(\widehat\lambda_{\ell,n}\) to obtain \(\widehat a_{\ell,n}\) via
\[
 s_{n+i}=\sum_{\ell=1}^m \widehat a_{\ell,n}
                   \widehat\lambda_{\ell,n}^{\,n+i},\qquad 0\le i<m .
\]
The mode-specific rate matters: replacing \(\lambda_\ell\) by \(\widehat\lambda_{\ell,n}\) in the true \(a_\ell\lambda_\ell^{n+i}\) changes that term by only \(O(n)\), using the factorization of a difference of integer powers. The new Vandermonde in the fixed exponents \(i\) has a uniformly bounded inverse. Hence
\[
 |\widehat a_{\ell,n}-a_\ell|=O(n|\lambda_\ell|^{-n}).
\]
A uniform rate tied solely to the smallest mode would not by itself justify this residue step. The logarithm branch is fixed by the nonaliasing bound above; invert \(w+w^2/2=2\log\lambda_\ell\) on the right half-plane. The known nonzero gate factor converts the recovered amplitude into multiplicity; rounding its estimate gives the integer eventually.

This turns each local finite pole list into a convergent finite-data replay, with at most \(2M+1\) consecutive samples for the rank and recurrence stages at any \(n\). It does not supply an effective stopping rule without quantitative bounds on noise, local separation, and the smallest positive score, nor does it assert any zero location unconditionally beyond the exact limiting dictionary.
