# Exact giant-component threshold at the harmonic square-root seam

December 10, 2026. Euler's prime-label graph above the three-factor threshold has a rank-one Buchstab kernel. At the [square-root contact seam](harmonic_joint_contact_poisson_square_root_transition_20261210.md) the kernel is instead an indicator of a hyperbolic region. Its top eigenvalue is explicit through one trigonometric equation, and the sample scale changes from \(y\log y\) to \(y\).

Fix \(C>1\) and \(X/y^2\to C\). Draw \(K\) independent uniform \(y\)-rough integers up to \(X\), with \(K/y\to c>0\). Put prime labels \(q\in(y,By]\) on vertices for any fixed \(B>C\); draw a simple edge if any sample is the product of the two distinct prime labels. Write \(L=\log C\), and let \(b_C\) be the unique root
\[
 b_C\cot(b_C L)=-\tfrac12,\qquad \frac{\pi}{2L}<b_C<\frac{\pi}{L}.
\]
Then a component of positive order \(y/\log y\) exists with high probability exactly when
\[
 c>c_*(C)=\frac{\sqrt C}{2}\sqrt{b_C^2+\tfrac14}.
\]
At or below this threshold the largest component is \(o_{\Pr}(y/\log y)\). The giant is unique above threshold. In particular
\[
 c_*(C)\sim \frac{\pi}{4\log C}\quad(C\downarrow1),
 \qquad
 c_*(C)\sim \frac{\sqrt C}{4}\quad(C\to\infty),
\]
where these evaluations concern the stated fixed-\(C\) threshold function. They do not assert uniformity in a moving \(C\).

## Derive the operator from the integer samples

Since \(X<y^3\) eventually, a rough integer can have at most two prime factors. A fixed pair \(q,p\) of distinct prime labels is produced by exactly one integer \(qp\) if \(qp\le X\), and by none if \(qp>X\). Poissonize the sample count with mean \(cy\). Occupancies of distinct semiprimes become independent, and the edge probability on eligible pairs is \(1-\exp[-cy/\Phi(X,y)]\sim (2c/C)\log y/y\). Here \(\Phi(X,y)\sim X/(2\log y)\) as in the seam contact law. The labels \(q/y\) become equidistributed with counting scale \(y/\log y\) by the prime number theorem. Thus the effective integral operator in Lebesgue type measure is
\[
 \frac{2c}{C}T_C,\qquad (T_C f)(s)=\int_1^{C/s} f(t)\,dt,\quad 1\le s\le C,
\]
and types above \(C\) are isolated in the limit. More formally, with all \(n\sim(B-1)y/\log y\) labels, the normalized type law is \(ds/(B-1)\), with kernel \((B-1)(2c/C)\mathbf1_{\{st\le C\}}\), which gives the same operator. The moving eligibility boundary has measure zero and the bounded kernels converge with their expected edge densities by the prime number theorem. The active kernel is irreducible: any two interior types have a common interval of possible neighbors just above 1. The [Bollobás–Janson–Riordan phase theorem](https://arxiv.org/abs/math/0504589) therefore gives the asserted criterion with \((2c/C)\|T_C\|\) in place of the displayed threshold. Deterministic sample counts follow by monotone coupling against Poisson counts with means \((c\pm\epsilon)y\) and then \(\epsilon\downarrow0\); continuity of the giant fraction at criticality gives the critical conclusion as well.

## A boundary-value computation of the Perron eigenvalue

If \(g=T_C^2 f\), differentiating the moving endpoint twice in the form
\[
 (s^2 g'(s))'=-C f(s)
\]
also gives \(g(C)=g'(1)=0\). For \(T_C^2 f=\lambda^2 f\), set \(x=\log s\), \(f(s)=s^{-1/2}h(x)\). The equation becomes
\[
 h''+(C/\lambda^2-1/4)h=0,\qquad h(L)=0,\qquad h'(0)=h(0)/2.
\]
The root \(b_C\) gives \(h(x)=\sin[b_C(L-x)]>0\) on the open interval, and \(\lambda=\sqrt C/\sqrt{b_C^2+1/4}\). Conversely a function with these boundary conditions satisfying the differential equation is indeed a \(T_C^2\) eigenfunction: subtract \(T_C^2 f\) from \(\lambda^2 f\), use the differential identity and both homogeneous boundary conditions to get zero. This positive eigenspace has dimension one by the ODE, so \(T_C f=\lambda f\) (the sign is positive since the kernel is nonnegative). A positive eigenfunction of this symmetric nonnegative kernel is Perron: a norm-eigenfunction can be chosen nonnegative by taking absolute values in its Rayleigh quotient, and a different eigenvalue would make it orthogonal to the strictly positive one. This establishes the norm and closes the formula. Finally \(b_C L\to\pi/2\) as \(L\downarrow0\), while \(b_C\to0\) as \(L\to\infty\), giving the two endpoint estimates.
