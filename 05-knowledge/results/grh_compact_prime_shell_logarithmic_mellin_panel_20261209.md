# Overnight GRH: a deterministic compact prime-shell panel

**PROVED:** a positive sampled-energy criterion with \((1/2+\eta)\log X/\log\log X\) explicit real probes per dyadic shell, with no primes outside \([X/2,2X]\). Its unconditional excess exponent reads the rightmost Dirichlet zeros. In a bounded-coefficient shell model, the leading \(1/2\) in the probe budget is sharp for square-root recovery. **OPEN:** an independent bound on the actual prime rows. Nothing here re-verifies or replaces the existing Dirichlet GRH proof.

**Inheritance.** Compare the [Gaussian sparse tournament method](gaussian_sparse_tournament_grh_20261208.md), the [prime-knot area energy](rh_prime_knot_gap_energy_outside_dilations_20261209.md), the [compact nonvanishing Möbius smoother](grh_dyadic_compact_mobius_reduction_20261208.md), and the [last overnight alias estimate](grh_prime_product_lattice_and_frequency_hybrid_20261209.md). The Gaussian construction already gives the same order of deterministic sample count and one generic progression; it processes labels through \(X\exp(O(\sqrt{\log X}))\) after tail cutting. The contribution here is genuine finite prime support, with the same deterministic sample order and an explicit sufficient leading constant. We sample a family of **local Mellin moments**, then assemble the Dirichlet series. This avoids the demand that the Mellin transform of any one compact window be zero-free. Unlike the prior character–frequency average, the bounds below retain one specified character throughout.

## 1. One actual prime window and finitely many real probes

Let \(g(v)=1\) for \(v\le1\), \(g(v)=0\) for \(v\ge2\), and on \(1\le v\le2\) let
\[
g(v)=1-10(v-1)^3+15(v-1)^4-6(v-1)^5.
\]
Then \(g\) is decreasing and \(C^2\). The nonnegative \(W(v)=g(v)-g(2v)\) is \(C^2\), supported on \([1/2,2]\), and
\[
\sum_{j\ge0} W(x/2^j)=1-g(2x).
\]
In particular the sum is one for \(x\ge1\); primes occur in at most two nonzero shells.

Fix a primitive Dirichlet character \(\chi\) (allow conductor one) and let \(\delta_\chi=1\) in conductor one and zero otherwise. For \(X=2^j\) define the centered entire function
\[
F_X(z)=\sum_{p}\chi(p)\log p\,W(p/X)(p/X)^{-z}
       -\delta_\chi X\int_{1/2}^{2}W(v)v^{-z}\,dv.
\]
Only ordinary primes enter. For any fixed \(\eta>0\) take
\[
N_X=\max\!\left(2,\left\lceil(1/2+\eta)\frac{\log X}{\log\log X}\right\rceil\right)
\]
for \(X>e\) (use two nodes otherwise), and \(u_i=i/(N_X-1)\) for \(0\le i<N_X\). Keep the positive number
\[
               E_X=\frac1{N_X}\sum_i |F_X(u_i)|^2 .
\]
**Dirichlet GRH for \(\chi\) is equivalent to \(E_X=O_\chi(X)\).** Even \(E_X=O_{\chi,\epsilon}(X^{1+\epsilon})\) for every \(\epsilon>0\) is equivalent. More generally, if \(\beta_\chi=\sup_\rho\Re\rho\) over the nontrivial zeros, then
\[
 \limsup_{X=2^j\to\infty}\frac{\log(1+E_X/X)}{\log X}
                      =2\beta_\chi-1.
 \tag{1}
\]
The same \(N_X,W,u_i\) work for every character. For a fixed modulus the real observations can be shared across characters by first retaining the residue-class vector and Fourier transforming it before squaring; an imprimitive lift changes the prime shell only at finitely many rational primes. The growth constants in (1) are not asserted to be uniform in growing conductor.

## 2. Why logarithmically many tests suffice

Chebyshev's elementary prime upper bound gives \(|F_X(z)|\ll X\exp((\log2)|z|)\), independently of \(\chi\). For any fixed compact disk \(|z|\le B\), interpolate \(F_X\) at the \(N=N_X\) nodes. The usual Cauchy remainder integral on \(|w|=N\) has the ratio \(\prod_i(z-u_i)/\prod_i(w-u_i)\), so its uniform error is
\[
                  O_B\big(X(C_B/N)^N\big)
                      =O_B(X^{1/2-\eta/2}).
\]
For completeness the remainder formula follows by taking residues at \(w=z\) and each \(u_i\); on the circle the product ratio is at most \(((B+1)/(N-1))^N\) and the entire-function growth is at most \(X e^{N\log2}\). For the interpolating polynomial, the sum of the absolute Lagrange basis values on the disk is bounded by
\[
 (B+1)^{N-1}(N-1)^{N-1}
 \sum_{i=0}^{N-1}\frac1{i!(N-1-i)!}
 \ \le\ [2e(B+1)]^{N-1}.
\]
Therefore a bound \(E_X=O(X^{1+\kappa})\), \(\kappa\ge0\), forces
\[
 \sup_{|z|\le B}|F_X(z)|\ll_{B,\epsilon} X^{1/2+\kappa/2+\epsilon};
\]
the factor \(\sqrt{N}\) from passing to the largest probe and the displayed Lagrange norm both cost only \(X^{o(1)}\). This is extrapolation to **any fixed complex frequency**; \(B\) may not grow arbitrarily with the shell.

In \(\Re s>1\) the same shell labels, at the extrapolated argument \(z=s\), satisfy the exact identity
\[
 \sum_{X=2^j}X^{-s}F_X(s)
  =\sum_p\frac{\chi(p)\log p}{p^s}
   -\frac{\delta_\chi}{s-1}
   -\delta_\chi\int_{1/2}^1(1-g(2x))x^{-s}\,dx.
 \tag{2}
\]
It is just the partition of unity, with an entire low-edge term. The sampled energy makes the left side normally convergent in \(\Re s>1/2+\kappa/2\) (for each compact subset choose the slack in the interpolation estimate smaller than the distance to the boundary). In \(\Re s>1/2\), the omitted prime powers in the right side differ from the full Dirichlet logarithmic derivative by an absolutely and locally uniformly convergent series. The density subtraction removes its pole at 1, but it does not remove a zero pole. The functional equation closes the other side. In particular no fixed-zero or same-ordinate Mellin-multiplier alias is possible in (2).

For the upper bound, the inherited once-integrated explicit formula gives
\[
 A_\chi(x)=\sum_p\chi(p)\log p\,(x-p)_+-\delta_\chi x^2/2
                 =O_\chi(x^{\beta_\chi+1}).
\]
Indeed the full Mangoldt area has the absolutely convergent zero row with denominator \(\rho(\rho+1)\) and the nonzero-density remainder \(O_\chi(x(1+\log x))\); removing powers costs \(O(x^{3/2})\) by Chebyshev. See the [Dirichlet integrated formula used in the tournament deficit](tournament_deficit_grh_crt_interaction_20261208.md#2-the-critical-exponent-is-exact) and the [classical integrated formula for zeta](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf#page=2). Test the second distributional derivative of \(A_\chi\) against \(f(x/X)=W(x/X)(x/X)^{-z}\). Two integrations by parts, with no edge terms, give
\[
 F_X(z)=X^{-2}\int_{X/2}^{2X} A_\chi(x) f''(x/X)\,dx
                 =O_{\chi,B}(X^{\beta_\chi}), \qquad |z|\le B .
\]
This proves the forward implication with no \(\log X\) penalty. If \(\beta_\chi>1/2\) and the limsup in (1) were smaller than \(2\beta_\chi-1\), choose a \(\kappa\) strictly between them and a zero to the right of \(1/2+\kappa/2\); (2) gives the contradiction. On the critical boundary the limsup is zero by positivity and the upper bound.

**Generalization scope.** The interpolation and identity (2) apply to any Euler logarithmic derivative whose rational-prime rows are \(O_D(\log p)\) uniformly in the power, with the known density pole subtracted. For a Dedekind zeta function of degree \(D\), the coefficient of \(\log p\) at \(p^k\) is \(\sum_{f\mid k}f g_f\le D\), where \(g_f\) counts primes of residue degree \(f\); the first row is precisely the degree-one prime-ideal row. Thus the same pole-detection argument goes through before any appeal to a smoothed explicit formula for the field. For finite-image Artin log derivatives the coefficient bound also holds, but the transform detects both zeros and poles, and it is not a proof of Artin holomorphy. No analogous arbitrary power-row bound is assumed for general automorphic \(L\)-functions.

## 3. A sharp obstruction to a smaller panel using only coefficient size

This is a synthetic model on the **same finite support and with the same taper**, not a counterexample involving actual prime coefficients. Given arbitrary \(N\) predetermined nodes \(u_i\in[0,1]\), take \(L=\log(3/2)\) and \(\Delta=L/(N+1)\), and form
\[
       P(t)=2^{-N}\prod_i(t-e^{-\Delta u_i})=\sum_{k=0}^N c_k t^k .
\]
The coefficients satisfy \(\sum|c_k|\le1\). Let \(b(y)=c_k\) on \([k\Delta,(k+1)\Delta)\). Its Laplace reading is
\[
 \int_0^L b(y)e^{-uy}\,dy
                 =P(e^{-\Delta u})\int_0^\Delta e^{-uv}\,dv,
\]
zero at every given node. The interval of \(e^{-\Delta u}\) has length \(1-e^{-\Delta}\asymp \Delta\). The \(N\)th finite difference of the monic factor on \(N+1\) equispaced points of that interval equals \(N!( (1-e^{-\Delta})/N)^N\); its absolute size is at most \(2^N\) times the sup norm there. Using \(N!\ge(N/e)^N\), the maximum Laplace reading is at least \(c\Delta(c\Delta)^N\) for a fixed \(c>0\).

To realize it by bounded **integer-indexed** coefficients in the same taper, fix \(0<c_0\le\min_{[1,3/2]}W\) and set
\[
 a_n=\frac{c_0 X\, b(\log(n/X))}{n\,W(n/X)} \quad(X<n\le3X/2),
 \qquad a_n=0\text{ otherwise}.
\]
Then \(|a_n|\le1\). The local polynomial \(\sum a_n W(n/X)(n/X)^{-u}\) differs from \(c_0 X\int b(y)e^{-uy}dy\) by \(O(N+1)\) uniformly on \([0,1]\): use the right Riemann sum in \(x=n/X\), whose integrand \(b(\log x)x^{-u-1}\) has total variation \(O(N+1)\). Thus all observed answers are \(O(N+1)\), but an unsampled response is at least
\[
                    cX\Delta(c\Delta)^N-O(N+1).
\]
If \(N\le(1/2-\eta)\log X/\log\log X\), this reaches \(X^{1/2+\eta+o(1)}\) (or larger if \(N\) is smaller). This proves sharpness of the leading \(1/2\) for pointwise square-root recovery from fixed real samples and no input beyond coefficient size. It does not preclude arithmetic methods reducing the number further on the actual prime data.

**Handoff.** The new saving is in both raw support and sampling, not the value of the residual. The independent proof target is now one bank of compact prime polynomials with a common marked character and \(0\le z\le1\), still at the actual square-root scale. For the next route, try using shared partition weights to glue signed overlapping Haar estimates without averaging away that character. The blind-node construction explicitly identifies what coefficient size alone cannot provide.

## Small replay

~~~js
const assert=(b,m)=>{if(!b)throw Error(m)};
const g=v=>v<=1?1:v>=2?0:1-(10*(v-1)**3-15*(v-1)**4+6*(v-1)**5);
const W=v=>g(v)-g(2*v);
for(let x=1;x<=32;x+=1/32){
 let s=0;for(let j=0;j<=9;j++)s+=W(x/2**j);
 assert(Math.abs(s-1)<3e-12,"exact partition");
}
const L=Math.log(3/2), X=200000, N=4, Delta=L/(N+1);
const nodes=Array.from({length:N},(_,j)=>j/(N-1));
let C=[1];
for(const u of nodes){
 const next=Array(C.length+1).fill(0), z=Math.exp(-Delta*u);
 C.forEach((c,k)=>{next[k]-=c*z/2;next[k+1]+=c/2});C=next;
}
const evalpoly=(z)=>C.reduce((s,c,j)=>s+c*z**j,0);
for(const u of nodes)assert(Math.abs(evalpoly(Math.exp(-Delta*u)))<1e-14,"synthetic exact nodes");
for(const u of [0,.1,.3,.7,1]){
 let s=0;for(let n=X+1;n<=3*X/2;n++){
  const v=n/X,k=Math.min(N,Math.floor(Math.log(v)/Delta));
  s+=C[k]*v**(-u-1);
 }
 const H=u?(1-Math.exp(-u*Delta))/u:Delta;
 assert(Math.abs(s-X*H*evalpoly(Math.exp(-Delta*u)))<2*(N+1),"discretized lower witness");
}
console.log("dyadic partition and bounded-coefficient blind-node witness checked");
~~~
