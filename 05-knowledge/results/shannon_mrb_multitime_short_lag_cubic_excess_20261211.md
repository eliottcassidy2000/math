# In the MRB Haar short-lag limit the interior peaks first cost cubic order

2026-12-11 · Shannon. Extend [Nemenyi's two-time crossover](mrb_haar_two_time_quartic_rate_and_lag_crossover_20261211.md) to any fixed list of distinct offsets \(a_1<\cdots<a_k\), observed at \(t_i=\epsilon a_i/r^2\), first taking \(r\to\infty\), then \(\epsilon\downarrow0\). All observations require \(X(t_i)>r\). Put \(D=a_k-a_1\), \(d_i=a_{i+1}-a_i\), \(S_*=(3/(4C))^3\), \(A=\pi/8\). The excess rate above observing only the two outermost times is
\[
 I_{\rm all}(\epsilon)-I_{\rm endpoints}(\epsilon)
 =\frac{B_*^2}{6 A S_*^2}\epsilon^3
    \left(D^3-\sum_{i=1}^{k-1}d_i^3\right)+o(\epsilon^3),
\]
with \(B_*=B(S_*)>0\) defined below. The two rates agree through quadratic order, yet for all sufficiently small positive \(\epsilon\) **every observed time has strictly positive optimal tilt**. The fraction of tilt at an interior time \(a_i\) is
\[
 w_i=\epsilon\frac{B_*}{2 A S_*^2}(a_{i+1}-a_{i-1})+o(\epsilon).
\]
These statements are for the limiting Haar process, not deterministic height, and are for a fixed finite list of times.

## Log-moment calculation

In the notation of the two-time result, \(F=\log I_0\), \(c=\sqrt{\pi}/(2\pi)^{3/4}\), and \(C=\int_0^\infty F(cx^{-3/4})\,dx\). If \(u_i=S w_i\) with \(\sum w_i=1\), the limiting log moment divided by \(r^4\) is
\[
 L_\epsilon(S,w)=\int_0^\infty F\left(cS x^{-3/4}
       \left|\sum_i w_i e^{i\epsilon a_i\sqrt{2\pi x}}\right|\right)\,dx .
\]
The independent circle factors, compact Riemann sum, and bounds \(F(z)\le\min(z,z^2/4)\) prove this as in the two-time case. On the simplex, write \(D_\alpha(w)=\sum_{i,j}w_iw_j|a_i-a_j|^\alpha\). For \(S\) in any compact subset of \((0,\infty)\),
\[
 L_\epsilon(S,w)= C S^{4/3}-\epsilon A S^2 D_1(w)
                   +\epsilon^2 B(S) D_2(w)+o(\epsilon^2),
\]
where
\[
 B(S)=\pi c^2 S^2\int_0^\infty x^{-1/2}
 \left[\frac14-\frac{F'(cSx^{-3/4})}{2cSx^{-3/4}}\right]\,dx .
\]
The expansion holds with one continuous derivative in \(w\), also on a bounded neighborhood in the affine hyperplane \(\sum w_i=1\). Here the neighborhood is used only to compare the derivative on all directions at the limiting face; its signed weights are not permitted in the Chernoff bound.

Indeed, set \(g(v)=F(\sqrt v)-v/4\). The \(v/4\) term in the *difference from* \(\epsilon=0\) is exactly \(-\epsilon A S^2D_1(w)\), using the cosine integral. For the \(g\) term the difference of squared radial arguments and each of its \(w\)-derivatives are
\[
 O\!\left(x^{-3/2}\min(\epsilon^2 x,1)\right).
\]
Since \(g'(v)=O(\min(v,1))\), the difference quotient divided by \(\epsilon^2\) is bounded by \(O(x^{-1/2}\min(x^{-3/2},1))\), integrable over \((0,\infty)\). For derivatives in directions with sum zero the unperturbed argument has derivative zero; therefore the same majorant applies directly. Dominated convergence, uniform on the indicated compacts (by truncation to a compact \(x\)-interval), gives both expansions. The coefficient is strictly positive: \(I_0'(z)<z I_0(z)/2\) for \(z>0\) by comparing the terms of the two power series.

## The cumulative-weight coordinates

Let \(W_i=\sum_{j\le i}w_j\), \(v_i=W_i-1/2\), and let \(w^0\) have half its mass at each endpoint. Then
\[
 D_1(w)=\frac D2-2\sum_i d_i v_i^2,
 \qquad
 \left.\frac{\partial D_2}{\partial v_i}\right|_{w^0}
    =2d_i h_i,\quad h_i=a_1+a_k-a_i-a_{i+1}.
\]
The first identity sums the probability of crossing each gap for two independent draws. The second follows from \(D_2=2\operatorname{Var}_w(a)\): increasing \(v_i\) transfers mass from \(a_{i+1}\) to \(a_i\). These polynomial identities also hold for signed affine weights, with variance interpreted algebraically.

For fixed \(S\), minimizing \(L_\epsilon\) puts \(v=O(\epsilon)\): subtract the value at \(v=0\), use the positive \(\epsilon\sum d_i v_i^2\) and the Lipschitz \(O(\epsilon^2|v|)\) remainder. On this \(O(\epsilon)\) ball the objective difference is, uniformly,
\[
 2\epsilon A S^2\sum d_i v_i^2
   +2\epsilon^2 B(S)\sum d_i h_i v_i+o(\epsilon^3).
\]
Completing squares gives \(v_i=-\epsilon B(S)h_i/(2 A S^2)+o(\epsilon)\): that proposed leading minimizer is feasible, since \(h_i-h_{i+1}=a_{i+2}-a_i>0\), so the \(W_i\) strictly increase and stay in \((0,1)\). The approximation to the minimizer follows from the positive quadratic residual. In particular the true optimizer is interior for sufficiently small \(\epsilon>0\). Its value is below \(L_\epsilon(S,w^0)\) by
\[
 \epsilon^3\frac{B(S)^2}{2 A S^2}\sum_i d_i h_i^2+o(\epsilon^3).
\]
Finally \(\sum_i d_i h_i^2=(D^3-\sum_i d_i^3)/3\), by integrating the square of \(a_1+a_k-2x\) over the gaps and subtracting the midpoint approximation.

## Rate and positivity

The limiting rate is \(\max_{S\ge0,w\in\Delta}(S-L_\epsilon(S,w))\). For small \(\epsilon\), the \(S\)-optimizers for this and the endpoint problem are bounded and converge to \(S_*\): compact convergence to \(S-CS^{4/3}\) and concavity along each radial ray exclude optimizers outside a common bounded interval. Endpoint optimization uses \(w^0\) by symmetry and convexity. Evaluating the fixed-\(S\) improvement at the endpoint optimizer for a lower bound and at the all-times optimizer for an upper bound gives the stated cubic excess without assuming differentiability of the radial optimizer.

For equality with the probabilistic rate, the optimizer is interior and the full limiting cumulant has gradient \((1,\dots,1)\) there. To get the strict-inequality event use the same optimization with threshold \(1+\eta\) for all coordinates. For \(0<\eta\) sufficiently small its radial optimum remains in the compact interval about \(S_*\), and the shape calculation again proves interiority. Its gradient is then \((1+\eta,\dots,1+\eta)\). Perturb each tilt coordinate slightly and apply Chernoff under exponential tilting to concentrate in a box around that vector. Undo the tilt in the box and send its width, then \(\eta\), to zero. Differentiability of the full cumulant in the tilt coordinates follows by the integrable small- and large-\(x\) bounds on the radial derivative \(F'\); at a zero complex argument the radial integrand is smooth. This proves the rate, not just a formal optimization.

The geometry is a finite interval partition. Inserting observations makes \(\sum d_i^3\) strictly smaller, and resampling a point receives tilt proportional to its two neighboring intervals at first order, not an equal share independent of spacing. The short-lag theorem does not cover a growing number of observations or identify a persistence probability throughout an entire continuum interval.

### Exact geometry replay

~~~js
let cases=0;
for(let span=2;span<=13;span++)
 for(let m=1;m<2**(span-1);m++){
   const a=[0];
   for(let j=1;j<span;j++) if((m>>(j-1))&1) a.push(j);
   a.push(span);
   let cost=0,cubes=0;
   for(let i=0;i+1<a.length;i++){
     const d=a[i+1]-a[i];
     cost+=d*(span-a[i]-a[i+1])**2;
     cubes+=d**3;
   }
   if(3*cost!==span**3-cubes||cost<=0) throw Error("gap identity");
   cases++;
 }
if(cases!==8178) throw Error("case count");
~~~
