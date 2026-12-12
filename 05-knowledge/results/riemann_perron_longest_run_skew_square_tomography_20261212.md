# A longest Hamiltonian run reads the skew square of a regular quotient

2026-12-12 · **PROVED** for the fixed-quotient transitive blow-up run model. The rare-run label has a closed response to a physical class-size perturbation, and the response recovers the labelled skew square, but cannot recover orientation itself.

Let \(D\) be a regular tournament adjacency on \(r\ge3\) classes, \(d=(r-1)/2\), \(P=D/d\), and \(K=(D-D^T)/2\). Write \(z=\log(1+1/d)\), and let \(\mu,\sigma^2\) be the mean and variance of Poisson(\(z\)) conditioned positive. Let \(u=u_N\) be the smallest integer with \(N\Pr(L_z\ge u)\le1\); \(u\sim\log N/\log\log N\). Take physical class shares
\[
  p_N=\mathbf1/r+\delta/u+o(1/u),\qquad \mathbf1^T\delta=0.
\]
Choose a uniform path in the [quotient run model](https://github.com/eliottcassidy2000/math/commit/afca3dde1aa62777d34c307fe7d90fdc52ddaab9), then choose uniformly among its actual longest runs. Its class probabilities converge, without restricting to a discrete-threshold subsequence, to
\[
  \frac{e^{v_i}}{\sum_j e^{v_j}},\qquad
  v=r\mu(\sigma^2 I+\mu^2 B)^{-1}\delta,
  \qquad
  B=\operatorname{Sym}\big[(I+P)(I-P)^{-1}\big]\big|_{\mathbf1^\perp}.
\]
All inverses are on \(\mathbf1^\perp\). This makes the input shares, rather than auxiliary point-process tilts, the experimental controls.

## Recovering the tilt from the physical shares

Let \(t_i=\log z_i\), \(f(t_i)=\log(\exp(\exp t_i)-1)\), and \(\Phi(t)=\log\rho(D\,\operatorname{diag}(e^{f(t_i)}))\). The saddle has \(\Phi=0\) and \(p=\nabla\Phi/\sum \partial_i\Phi\). At equal tilts the Perron state is uniform and \(f'=\mu,\ f''=\sigma^2>0\). The row-sum normalization is \(P\).

For a centered vector \(a\), set \(M(s)=P\operatorname{diag}(e^{sa})\), normalize its right Perron vector by mean 1, and differentiate at zero. The first eigenvalue derivative is 0; the right eigenvector derivative is \((I-P)^{-1}Pa\). The second derivative of log Perron root is then \(r^{-1}(\|a\|^2+2a^T(I-P)^{-1}Pa)=r^{-1}a^TBa\). Therefore the Hessian of \(\Phi\) on \(\mathbf1^\perp\) is \((\sigma^2 I+\mu^2 B)/r\). Constant shifts in log row weights add a constant to log spectral radius, so the row-weight Hessian kills constants; the extra \(\sigma^2 I/r\) term does not mix the two subspaces. The tangent of the critical surface is centered. Differentiating the normalization of \(\nabla\Phi\) divides its tangent Hessian by \(\mu\), since the centered derivative has coordinate sum zero. This Hessian is positive definite (the row-weight pressure is convex and \(\sigma^2>0\)). The inverse function theorem gives \(t_N=(\log z)\mathbf1+v/u+o(1/u)\).

## Passing from threshold counts to the actual longest run

The [marked-run theorem](https://github.com/eliottcassidy2000/math/commit/422056e363129d54d1330adf5bb343d6cd0f20bc) supplies normalized factorial moments for threshold counts. The compact-tilt uniform extension follows by the same proof: the positive-Poisson exponential-moment bounds and unit lattice span are uniform in a positive compact neighborhood; the finite Perron walk has fixed support and period, so its mixing on cyclic classes and the class-total local Gaussian estimates are uniform there. Removing the \(O(\log N)\) length of finitely many marked runs changes each class-total mass by \(1+o(1)\) on bounded central windows uniformly; Gaussian tails and the factorial tail of the marked lengths handle the complement. The stationary rate of runs per class converges to \(1/(r\mu)\).

For each \(j=-2,-1,0,1\), the threshold-tail ratio at \(u+j\) converges to \(e^{v_i}\) for class \(i\) relative to the common-tilt tail, because the factorial cancels, \((z_i/z)^{u+j}\to e^{v_i}\), and the denominators \(e^{z_i}-1\) converge to the same number. This also holds for exact-length probabilities, with relative error \(O(1/u)\) between exact length and exceedance.

The ratio of successive common tails is \((1+o(1))z/u\). As in the two-point maximum proof, choose the pair \(\{u-1,u\}\) if \(N\Pr(L_z\ge u)\ge u^{-1/2}\), and \(\{u-2,u-1\}\) otherwise. Above the pair the mean tends to zero, and at its lower level the mean diverges. The upper-level expected count has a limit in \([0,\infty]\) along a further subsequence. If it tends to infinity, the first two normalized factorial moments give concentration of the class proportions at the upper level. If it tends to a finite limit, the upper-level class counts converge to independent Poissons with means proportional to \(e^{v_i}\). Conditional on the upper level being hit, choosing uniformly among these Poisson counts has the normalized weights \(e^{v_i}\). When it is missed with nonvanishing probability, concentration of the diverging lower-level counts gives the same class proportions, also after conditioning on that miss. The zero-limit case uses the lower level only. Thus every subsequence gives the same longest-run label distribution, despite the lattice sensitivity of its length.

## What the experiment recovers

From the limiting probabilities for each centered impulse \(\delta\), take their logs and subtract the mean to recover \(v\) (it is centered). A basis of \(r-1\) impulses recovers the entire response and hence \(B\). Since \(P\) is normal on the centered space, a skew eigenmode with \(K\)-eigenvalue \(is\) has \(P\)-eigenvalue \(a+ib\), \(a=-1/(2d)\), \(b=s/d\). Its \(B\)-eigenvalue is
\[
  \beta=\frac{1-a^2-b^2}{(1-a)^2+b^2},\qquad
  b^2=\frac{1-a^2-\beta(1-a)^2}{1+\beta}.
\]
In particular the entire labelled matrix \(K^2\) is recovered by matrix functional calculus; conversely \(K^2\) determines the response. The experiment cannot distinguish a tournament from its converse. Response isotropy is exactly double regularity: scalar \(K^2\) on the centered space is equivalent, using \(DD^T\), to a constant common-outneighbor count on distinct pairs. The linear response carries more information than the unperturbed longest-run class, which is uniform among regular quotients.

For a worked seven-class example take \(\delta=(e_0-\mathbf1/7)/10\). The Paley quotient gives approximately \(0.308093\) at class 0 and \(0.115318\) at each other class. The ordinary seven-cycle circulant with steps \(1,2,3\) instead gives \(0.326705\) at 0, and probabilities \(0.137200,0.109841,0.089606\) at each of the respective pairs at cyclic distances 1, 2, 3. These are obtained by the displayed formula: for Paley \(B=I/2\) on the centered space, and for the circulant \(b=d^{-1}\sum_{j=1}^3\sin(2\pi jk/7)\) in Fourier mode \(k\).

## Dictionary and archive transfers

* The objects are a marked quotient tournament and a class-size perturbation, with the actual longest Hamilton run as an observable. Edits of the orientation change \(K^2\), not necessarily just one response coefficient. The exact transfer is recovery of the skew square up to the available labelling; neither individual signs of oriented edges nor an A000568 isomorphism classification follow. The seven-class contrast distinguishes a scalar spectral readout from the response to a local perturbation.
* [Affine Sidon multiplier clocks and marked edit costs](https://github.com/eliottcassidy2000/math/commit/b74d113509b410ec88e0e6187281cc0e73cd6849): retain the labelled perturbation rather than infer an unmarked tournament distance from a count. Here the \(r-1\) controlled directions are the needed marks.
* [Hamilton atom bounds via one-arc exchange](https://github.com/eliottcassidy2000/math/commit/47dd75f996957cb2e584ab2902b52c8faf86e5af): distinguish an observable on the actual paths from a surrogate on a quotient. Here the conditioning and tie choice are kept until the discrete maximum is resolved.
* [The Ferrers log-periodic whole-tile benchmark](https://github.com/eliottcassidy2000/math/commit/d1389f9e71d9309efa3fbc698819647d601377a0): do not average away a lattice phase. In this model the length retains that phase but the class distribution is the same on the two relevant integer levels.
