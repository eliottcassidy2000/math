# At fixed harmonic mass, far-right Artin Pick blocks tend to a finite time interval

The [harmonic-mass thresholds](artin_pick_total_reciprocal_mass_sparse_tails_20261210.md) say sufficiently small mass passes, while sufficiently large mass detects a failure. The intermediate mass has an exact limiting geometric object, independent of the spacing of the nodes: a Paley--Wiener time interval of length **twice the mass**. Its form contains only prime powers whose logarithms fit inside this interval. This gives a representation-dependent limiting transition problem, not a proof that the form is positive.

Fix a nontrivial Artin representation. Consider any sequence of finite blocks of distinct real nodes \(s_i=1/2+x_i\), with
\[
 P=\min_i x_i\longrightarrow\infty,\qquad H_P=\sum_i x_i^{-1}\longrightarrow H>0.
\]
Put \(T=2H\). Let \(D_\infty(s)\) be the archimedean and conductor part of the completed log derivative. Set
\[
 q_n=\begin{cases}
 n^{-1/2}\operatorname{tr}(F_p^b\mid V^{I_p})\log p,& n=p^b,\\
 0,&\text{otherwise}.
 \end{cases}
\]
For a complex function \(f\) on \([0,T]\), extended by zero, let \(\widehat f(y)=\int_0^T f(t)e^{-iyt}\,dt\). On its logarithmic Fourier-energy domain the limiting form is
\[
 \mathcal W_T(f)=
 \frac1{2\pi}\int_{\mathbb R}
   2\Re D_\infty(1/2+iy)\,|\widehat f(y)|^2\,dy
 -2\Re\sum_{2\le n\le e^T}q_n
    \int_0^{T-\log n}\overline{f(t+\log n)}f(t)\,dt .
\]
The domain consists of \(f\in L^2[0,T]\) with \(\int\log(2+|y|)|\widehat f(y)|^2\,dy<\infty\). Then:

* **If \(\mathcal W_T\) has a negative vector, every sufficiently late block in the sequence fails.**
* **If \(\mathcal W_T(f)>0\) for all nonzero vectors of its domain, every sufficiently late block passes strictly.**

No claim is made at masses with a nontrivial nullspace and no negative vector. Neither statement assumes the conjectures.

## Why the model spaces converge to a time interval

Normalize the finite Blaschke product as \(B_P(z)=\prod_i(x_i-z)/(x_i+z)\). Since
\[
 \log B_P(z)=-2H_Pz+O(|z|^3H_P/P^2)
\]
on every fixed compact set for sufficiently large \(P\), it tends to the inner function \(B(z)=e^{-Tz}\), also pointwise along the imaginary axis. The kernel span of the finite block is the model space \(K_{B_P}=H^2\ominus B_PH^2\), with projected reproducing kernel
\[
 k_{B_P,w}(z)=\frac{1-\overline{B_P(w)}B_P(z)}{z+\bar w},\qquad \Re w>0.
\]
The projections onto \(K_{B_P}\) converge strongly to that onto \(K_B\). Indeed multiplication by \(B_P\) converges strongly by dominated convergence on the boundary, and the adjoints do so first on ordinary reproducing kernels and then by density. Under the Laplace transform multiplication by \(e^{-Tz}\) delays a function by \(T\); hence \(K_B\) corresponds exactly to \(L^2[0,T]\).

On a finite kernel span the original Pick quadratic form is already the displayed formula with \([0,\infty)\) for the time domain and the sum over all \(n\). To see this, the archimedean contribution is the polarized Poisson integral, as in the mass pass proof. Each Euler term is a time translation, since for \(f(t)=\sum_i c_i e^{-\bar x_i t}\) the integral of \(\overline{f(t+\log n)}f(t)\) has the \(i,j\) entry \(n^{-x_i}/(x_i+\bar x_j)\). On time support \([0,T]\), each translation beyond \(T\) has zero overlap. Thus, below the first available prime-power log the limiting test sees archimedean data only; it acquires the remaining local arithmetic at exactly the allowed time shifts.

## A negative limiting witness transfers to every spacing

For each fixed \(a>1/2\), the products \(B_P(z)\) are uniformly bounded on \(\Re z=-a\) once \(P>2a\), by the model-space product estimate. Consequently finite sums of the kernels \(k_{B_P,w}\) converge on both boundary lines \(\Re z=0,-a\) with an integrable majorant after squaring (their pointwise size is \(O(1/(1+|y|))\)). The convergence includes the logarithmic weight on \(\Re z=0\). The shifted line controls \(e^{at}f(t)\), so the Euler terms converge by the uniform tail bound
\[
 \left|\int_0^\infty\overline{f(t+\log n)}f(t)\,dt\right|
   \le n^{-a}\|e^{at}f\|_2\|f\|_2.
\]
In the limiting space those projected kernels are exactly the clipped exponentials \(e^{-\bar w t}{\bf1}_{[0,T]}(t)\).

These clipped exponentials are dense for the form on compact time support. First shrink support slightly into \((0,T)\) and mollify: dilation, translation and convolution are continuous for the Fourier norm weighted by \(1+\log(2+|y|)\), by dominated approximation from bounded frequency. Then approximate the resulting smooth function in \(C^1[0,T]\) by finite sums of \(e^{-jt}\), using polynomial approximation in \(e^{-t}\) with one derivative. The zero-extended \(C^1\) error has Fourier bound \(O((1+|y|)^{-1})\) times that norm, which controls the weight. The prime part is bounded on the fixed interval, being a finite sum of translations. So any negative limiting vector has a negative clipped-exponential witness and hence nearby negative vectors in every late finite span.

## Strict limiting positivity also transfers

Suppose instead that infinitely many blocks fail strict positivity, and choose norm-one time vectors \(f_P\) in their model spaces with \(\mathcal W(f_P)\le0\). Model-space reflection gives the uniform bound \(\|e^{at}f_P\|_2\ll_{a,H}1\) for each fixed \(a\), so the prime part of the form is uniformly bounded and the time-domain tails are tight. The archimedean real weight is bounded below and grows as a positive multiple of \(\log(2+|y|)\). It follows that the Fourier energy weights of \(f_P\) are uniformly bounded, making their frequency tails tight too. Together these imply precompactness in \(L^2\): truncate both in time and frequency, whose composition is Hilbert--Schmidt, and let both truncations grow.

Pass to a strongly convergent subsequence with limit \(f\) of norm one. Strong convergence of the model-space projections puts it in \(L^2[0,T]\). The archimedean part is lower semicontinuous by its lower bound and Fatou's lemma, while the prime part is continuous along this subsequence by the shifted tail estimate and strong \(L^2\) convergence for each fixed translation. Therefore \(\mathcal W_T(f)\le0\), contradicting the strict limiting hypothesis.

## Consequence for the transition question

The domains nest as \(T\) increases, and any negative witness persists at all longer time lengths. For small \(T\) the form is strictly positive: no prime translation fits when \(T<\log2\), and \(|\widehat f(y)|^2\le T\|f\|_2^2\) makes the possible archimedean loss on a fixed bounded frequency interval arbitrarily small. If joint Artin holomorphy/GRH fails, some finite far-right Pick block fails by the integer uniqueness criterion. Its negative time vector is exponentially decaying and may be truncated at large \(T\) with convergence in the form, so the limiting family eventually has a negative vector. Thus what matters between the small- and large-mass regimes is a finite prime-shift variational problem on an interval, not the detailed placement of the far-right nodes.


## Stronger conclusion: the fixed low eigenvalues converge

Normalize finite Pick eigenvalues by their own Cauchy Gram \(C_0\), i.e. use the Rayleigh quotient relative to unit Hardy norm, not the raw matrix in a possibly near-colliding nodal basis. For every fixed \(j\), the \(j\)-th such eigenvalue (in increasing order) converges to the \(j\)-th eigenvalue of \(\mathcal W_T\) on unit \(L^2[0,T]\). The limiting form is closed and bounded below: its archimedean part is equivalent, up to a bounded term, to the logarithmically weighted Fourier norm; the finite prime shifts are bounded. Its resolvent is compact from fixed time support and the frequency tightness of bounded-form sets.

For the upper min–max bound, take a \(j\)-dimensional subspace of the limiting form domain arbitrarily close to optimal and approximate a basis by finite clipped-exponential sums. Their same kernel approximants in the finite spaces converge in norm and in the form, hence all Rayleigh quotients on their span converge uniformly. For the lower bound, along a subsequence realizing the lower limit of the \(j\)-th finite eigenvalue choose orthonormal first-\(j\) eigenvectors. Their form values are bounded above by the upper min–max estimate. The time/frequency compactness argument applies to each and yields \(j\) orthonormal limits in \(L^2[0,T]\). Lower semicontinuity applied to any linear combination shows the Rayleigh quotient on their span is at most the limiting \(j\)-th finite eigenvalue. This gives the reverse min–max inequality. Thus a null limiting eigenvalue is a genuine borderline, rather than a loss of control from near-colliding arguments.
