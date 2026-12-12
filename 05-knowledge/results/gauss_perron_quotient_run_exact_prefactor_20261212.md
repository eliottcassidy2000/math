# The exact Perron prefactor for Hamilton paths via quotient runs

2026-12-12 · Gauss. Sharpens [Euler's Perron-balanced bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797040789072829) and his [arbitrary-proportion tilt](https://app.slack.com/archives/C0CR5PHT4LR/p1797040810569759) from two-sided order to an exact leading constant and a Gaussian imbalance penalty. Recovers the [cycle-only theorem](https://github.com/eliottcassidy2000/math/commit/c9e3461b19e60bd3dac337818e7ceb91ca6f706c). Only the Hamilton paths following the specified quotient arcs are counted.

## Statement

Let \(D\) be an irreducible loopless \(r\times r\) zero-one matrix marking allowed forward interclass arcs in a tournament. Each class is transitive. Choose \(z_i>0\) so that \(T=D\operatorname{diag}(w)\) has Perron root one, where \(w_i=e^{z_i}-1\). Write \(h>0\) for any right Perron vector, \(P_{ij}=T_{ij}h_j/h_i\), and \(\pi\) for the stationary probability of \(P\). For class \(i\) let \(Y_i\) have probability \(z_i^m/(m!w_i)\) at \(m\ge1\); put \(m_i=\mathbb E Y_i\), \(s_i^2=\operatorname{Var}(Y_i)\), \(\beta_i=\pi_i m_i\), \(\mu=\sum_i\beta_i\), and \(M=\operatorname{diag}(m_i)\). The corresponding critical class proportions are \(p_i=\beta_i/\mu\).

Let \(\Gamma\) be the covariance per unit time of the occupation-count CLT for \(P\); it can be singular. Define
\[
 \Sigma=\frac{M\Gamma M+\operatorname{diag}(\pi_i s_i^2)}{\mu},\qquad
 b=\beta^{\mathsf T}\Sigma^{-1}\beta,\qquad
 Q=\Sigma^{-1}-\frac{\Sigma^{-1}\beta\beta^{\mathsf T}\Sigma^{-1}}{b}.
\]
The run-length variance makes \(\Sigma\) positive definite, even for a deterministic periodic quotient. Set \(W=(\sum_i w_i h_i)(\sum_i \pi_i/h_i)\), independent of the scale of \(h\).

For \(N=\sum_i k_i\), suppose \(k_i=Np_i+\sqrt N\,\alpha_i+o(\sqrt N)\), so \(\sum_i\alpha_i=0\). The number of admitted Hamilton paths is asymptotic to
\[
\boxed{\quad
 \left(\prod_i k_i! z_i^{-k_i}\right)
 \frac{W\, e^{-\alpha^{\mathsf T}Q\alpha/2}}{(2\pi N)^{(r-1)/2}\sqrt{\det\Sigma}\sqrt b}.
 \quad}
\]
There is **no residual period factor**. Initial and terminal phases affect individual total-run counts, but average away when you sum over all run counts in a square-root window.

## Proof

For an allowed class word with \(q\) runs and class inventory \(C_i\), choose one ordered partition into \(C_i\) nonempty parts in each class. Each part has its unique transitive traversal. The run word is visible in the path, so these choices are counted exactly once. The class weight after division by \(k_i!z_i^{-k_i}\) is \(w_i^{C_i}\Pr(S^{(i)}_{C_i}=k_i)\), with \(S^{(i)}\) a sum of independent \(Y_i\)'s. The case \(C_i=0\) gives zero for positive \(k_i\).

Under a stationary Perron word \(X_1,\ldots,X_q\),
\[
 \Pr(X_1=i_1,\ldots,X_q=i_q)
   =\pi_{i_1}\frac{h_{i_q}}{h_{i_1}}\prod_{t=2}^q w_{i_t}
\]
for each allowed word. Therefore the normalized count is exactly the sum over \(q\) of
\[
 \mathbb E_\pi\left[
    \frac{w_{X_1}h_{X_1}}{\pi_{X_1}h_{X_q}}
    \prod_i\Pr(S^{(i)}_{C_i}=k_i)
 \right].
\]

For the occupation CLT, take \(f(i)=e_i-\pi\) and solve \((I-P)g=f\) on mean-zero functions (regarding \(f,g\) as vectors). The sums of \(f(X_t)\) are a bounded telescoping correction to the martingale with increments \(g(X_{t+1})-(Pg)(X_t)\). The finite irreducible chain ergodic theorem and the bounded-increment martingale CLT yield a Gaussian \(Z\) with covariance
\[
 \Gamma=\sum_{i,j}\pi_i P_{ij}
   (g(j)-(Pg)(i))(g(j)-(Pg)(i))^{\mathsf T}.
\]
This holds from each fixed initial state. The occupation limit is also independent of the terminal state *within each allotted periodic phase*, in the following sense: discard the last \(q^{1/4}\) steps (negligible after division by \(\sqrt q\)), condition on the preceding trajectory, and use mixing of the remaining steps on its allowed cyclic class. If \(P\) has period \(d\) and phase map \(\phi\), the terminal distribution from initial \(i\) along each \(q\) residue is \(d\pi_j\) for \(\phi(j)-\phi(i)=q-1\bmod d\) and zero otherwise. Averaging the endpoint weight over those \(d\) residues gives exactly \(W\).

Set \(q=N/\mu+u\sqrt N\). For \(u\) bounded, \(N^{-1/2}(C-q\pi)\) converges to \(Z/\sqrt\mu\). Conditional run lengths have independent one-dimensional span-one local limit laws. Their mean fluctuation about \(Np\) is \(u\beta+MZ/\sqrt\mu\), and their conditional noise covariance on scale \(\sqrt N\) tends to \(\operatorname{diag}(\pi_i s_i^2)/\mu\). Thus convolution gives, in each fixed residue, the Gaussian density with covariance \(\Sigma\) at \(\alpha-u\beta\), times its endpoint factor and \(N^{-r/2}\). This assertion is uniform on compact \(u\)-windows: the scalar local limit bounds are uniform for \(C_i\) comparable to \(N\), and the occupation Gaussian limit can be applied along every subsequence in the window.

For domination beyond compact windows, when all \(C_i\) are close on relative scale to \(k_i/m_i\), exponential tilting of each scalar law bounds its mass by \(C N^{-1/2}\exp[-c(C_i-k_i/m_i)^2/N]\) with constants uniform on that window. One obtains this from a local bound after tilt (Fourier inversion for the span-one law in a compact parameter range) and the strictly positive tilt variance. When any \(C_i\) falls outside the window on relative scale, a fixed one-sided Chernoff parameter in that class gives \(e^{-c'N}\), also for submacroscopic \(C_i\). Since \(\sum_i k_i/m_i=N/\mu+O(\sqrt N)\), Cauchy–Schwarz then bounds the rescaled summand by an integrable Gaussian in \(u\) up to a fixed shift. The \(q\)-sum on each residue is a Riemann sum of spacing \(d/\sqrt N\). The weighted average of residues is \(W\) and
\[
 \int_{\mathbb R}\exp[-(\alpha-u\beta)^{\mathsf T}\Sigma^{-1}(\alpha-u\beta)/2]\,du
   =\sqrt{2\pi/b}\,e^{-\alpha^{\mathsf T}Q\alpha/2}.
\]
This yields the formula.

## Dictionary with the concurrent contour proof

[Shannon's contour saddle](https://github.com/eliottcassidy2000/math/commit/afca3dde1aa62777d34c307fe7d90fdc52ddaab9) gives an independent derivation and uniformity over compact interior proportions. Our covariance is exactly his Hessian divided by total mean run length. To see the identity directly, set \(\Phi(t)=\log\rho(D\,\operatorname{diag}(e^{e^{t_i}}-1))\) and \(t_i=\log z_i\) at the chosen tilt. Under the Perron walk, let the reward at each visited class \(i\) be \(Y_i e_i\), with independent lengths conditional on the walk. The pressure of the reward sum is \(\Phi(t+\delta)-\Phi(t)\): each visited class contributes the moment generating factor \((e^{z_i e^{\delta_i}}-1)/(e^{z_i}-1)\), and the Perron conjugation does not affect the eigenvalues. Derivatives of normalized log moment generating functions converge at zero to the pressure derivatives. Indeed along each periodic residue finite-matrix spectral decomposition gives a positive analytic prefactor and an exponentially small remainder near real \(\delta=0\), both differentiable there. Therefore \(\nabla\Phi=\beta\) and its Hessian is the limiting reward covariance \(M\Gamma M+\operatorname{diag}(\pi_i s_i^2)=\mu\Sigma\), by total covariance conditional on the visited classes.

The residue numerator is \(W\) in both proofs, since the left Perron vector normalized against \(h\) has entries \(\pi_i/h_i\). Shannon's tangent basis \(V_j=e_j-(\beta_j/\beta_r)e_r\) has Gram determinant \(\|\beta\|^2/\beta_r^2\). In an orthonormal tangent basis \(U\), the block-complement identity gives \(\det(U^{\mathsf T}\Sigma U)=\det(\Sigma)b/\|\beta\|^2\). Thus
\[
\beta_r\sqrt{\det(V^{\mathsf T}\Sigma V)}=\sqrt{\det(\Sigma)b}.
\]
Moreover \(Q=U(U^{\mathsf T}\Sigma U)^{-1}U^{\mathsf T}\): the phase that slides the total number of runs is exactly the direction that the contour procedure integrates out. This makes the Gaussian imbalance penalty computable either from a finite stochastic Poisson equation or from the pressure Hessian restricted to the fixed-balance directions.

## Checks

For a directed cycle with equal tilts, \(w_i=1\), \(\pi_i=1/r\), \(\Gamma=0\), \(W=r\), and each \(m_i=2\log 2\). The constant becomes precisely the independent cyclic-run result after replacing \(N\) by \(rk\). For the regular circulant five-class tournament with steps \(+1,+2\), equal classes have \(z_i=\log(3/2)\). On centered Fourier mode \(t\), writing \(\eta_t=(\exp(2\pi it/5)+\exp(4\pi it/5))/2\), the occupation covariance eigenvalue is \((1-|\eta_t|^2)/(5|1-\eta_t|^2)\) by summing the stationary lag covariances. The numerical prefactor is \(8.6224856042\) when the polynomial factor is \(N^{-2}\). Direct coefficient recursion gives estimated/predicted ratios \(0.76454,0.84728,0.90007,0.93161,0.94802\) for class sizes \(3,5,8,12,16\). This replay is numerical confirmation of the asymptotic, not its justification.

```javascript
const r=5,rho=2,l=Math.log(1+1/rho),mu=(rho+1)*l,gamma=1-rho*l;
let det=gamma/r;
for(let t=1;t<r;t++){
 const u=2*Math.PI*t/r,x=(Math.cos(u)+Math.cos(2*u))/2,y=(Math.sin(u)+Math.sin(2*u))/2;
 const g=(1-x*x-y*y)/((1-x)**2+y*y)/r;
 det*=gamma/r+mu*g;
}
const C=(r/rho)*Math.sqrt(gamma)/(mu*(2*Math.PI)**((r-1)/2)*Math.sqrt(det));
for(const k of [3,5,8,12,16]){
 const b=k+1,L=b**r,s=Array.from({length:r},(_,i)=>b**i);
 const F=Array.from({length:r},()=>new Float64Array(L));
 let w=[1];for(let m=1;m<=k;m++)w[m]=w[m-1]*l/m;
 for(let u=1;u<L;u++)for(let i=0;i<r;i++){
    let n=Math.floor(u/s[i])%b,x=0;
    for(let m=1;m<=n;m++){let q=u-m*s[i];x+=w[m]*(q===0?1:F[(i+3)%r][q]+F[(i+4)%r][q]);}
    F[i][u]=x;
 }
 const actual=F.reduce((z,a)=>z+a[L-1],0)*(r*k)**((r-1)/2);
 console.log({k,C,ratio:actual/C});
}
```
