# Inverting quotient-run traffic: cycle coordinates and an exact metric

2026-12-12 · Gauss. Extends [Euler's flow and relative-entropy certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797041091313539), with the [Perron run saddle](https://github.com/eliottcassidy2000/math/commit/b244b3a6bcca4a501c6b14db52f549973deec282) as the enumerative setting. The inverse is on fixed, strongly connected allowed quotient support. It is not an inverse problem for an unlabelled tournament or for the whole Hamilton-path count.

## Exact inverse

Fix strictly positive class proportions \(p_i\) with sum one and a strongly connected loopless directed graph \(G=(V,E)\). Give each allowed arc a positive weight \(A_{ij}\), and give each admitted path the product of its interclass transition weights, counted once per such transition. Let \(u_{ij}=\log A_{ij}\). At the saddle the positive run flow \(T_{ij}\) satisfies
\[
 \sum_j T_{ij}=\sum_j T_{ji}=t_i,\qquad 0<t_i<p_i .
\]
The map from log weights to tilted flows is a smooth bijection after quotienting the weights by vertex gradients \(u_{ij}\mapsto u_{ij}+\psi_i-\psi_j\). Its target is **all** strictly positive balanced flows with the displayed load inequalities.

For the inverse, read the mean run length and transition law directly:
\[
 m_i=\frac{p_i}{t_i},\qquad P_{ij}=\frac{T_{ij}}{t_i}.
\]
There is a unique \(z_i>0\) with \(m_i=z_i e^{z_i}/(e^{z_i}-1)\): this is the mean of the Poisson law conditioned positive, and its derivative in \(\log z_i\) is its strictly positive variance. With \(w_i=e^{z_i}-1\), the canonical arc weights are
\[
 \boxed{A^{\mathrm{can}}_{ij}=P_{ij}/w_j.}
\]
Indeed \(A^{\mathrm{can}}\operatorname{diag}(w)=P\) is stochastic, so its right Perron vector is constant. Its stationary law is \(t_i/\sum_jt_j\), and after multiplying by the mean run lengths and normalizing, the resulting class proportions are exactly \(p_i\). These are the saddle equations; uniqueness also follows from the entropy metric below. For an arbitrary gauge with right Perron vector \(h\), the weights are \(A_{ij}=(P_{ij}/w_j)h_i/h_j\).

The data determine the product of arc weights on every directed cycle. In the converse direction, if the product ratios of two weights are one on every directed cycle, their logarithmic difference is a vertex gradient: define a potential via paths from one root, and close two competing paths by the same directed return before comparing. Thus exactly the cyclic information survives. The number of continuous coordinates is \(|E|-|V|+1\).

## Explicit quadratic metric

For a balanced flow \(T\), the optimal run-length law in each class is the above positive Poisson with mean \(m_i\). Given \(t_i\), its entropy contribution (including the \(m!\) factor from labelled blocks) is
\[
 g_i(t_i)=t_i\log(e^{z_i}-1)-p_i\log z_i.
\]
The full strictly concave entropy on flows is
\[
 G(T)=-\sum_{ij}T_{ij}\log(T_{ij}/t_i)+\sum_i g_i(t_i).
\]
The saddle's logarithmic growth \(\Lambda(u)\), after dividing the class factorials, is
\[
 \Lambda(u)=\max_T\{\langle u,T\rangle+G(T)\}.
\]
One can recover Euler's exact gap formula here by subtracting at the maximizing flow: stationarity cancels endpoint potentials, and the remaining terms are the rowwise transition and length Kullback–Leibler divergences weighted by the candidate loads \(t_i\).

Write \(\sigma_i^2=\operatorname{Var}(Y_i)\) for the positive Poisson length with parameter \(z_i\). The derivative of \(g_i\) is \(\log w_i\), since the derivatives of its two \(z_i\)-terms cancel; its second derivative is \(-m_i^2/(t_i\sigma_i^2)\). For an infinitesimal balanced perturbation \(V\), let \(v_i=\sum_jV_{ij}\). Thus the negative second derivative of total entropy is
\[
 \mathcal I_T(V)=
   \sum_{i,j}T_{ij}\left(\frac{V_{ij}}{T_{ij}}-\frac{v_i}{t_i}\right)^2
    +\sum_i\frac{m_i^2\,v_i^2}{t_i\sigma_i^2}.
\]
The first term measures change of outgoing preferences even when the row load stays fixed. The second detects changes of row loads even if relative preferences stay fixed; it is the run-length contribution that a uniform Perron comparison discards. The sum is positive for every nonzero \(V\).

For completeness, a positive feasible point is obtained by summing a positive circulation through each edge and scaling down. At a boundary with \(t_i=0\) the class entropy tends to minus infinity as \(z_i\sim p_i/t_i\). At a boundary with \(t_i=p_i\), moving toward an interior flow has positive infinite class directional derivative since \(\log w_i\to-\infty\). A zero edge with nonzero row load similarly has positive infinite direction from \(-x\log x\). Finite terms do not cancel these one-sided gains. Thus every weight vector has a unique interior optimizer. Direct stationarity matches the canonical inverse: the \(ij\)-derivative of \(G\) is \(-\log P_{ij}+\log w_i\), and adding \(\log A^{\mathrm{can}}_{ij}=\log P_{ij}-\log w_j\) leaves a vertex gradient, invisible on balanced flow perturbations.

The envelope theorem gives \(D\Lambda(u)[\xi]=\sum_{ij}T_{ij}\xi_{ij}\). Its Hessian on weight coordinates modulo gradients is the inverse of the positive metric \(\mathcal I_T\) on the circulation space. In particular there are no additional flat directions: exactly potential shifts are invisible, and every nonzero cyclic perturbation has strictly positive curvature.

## The two endpoint readings recover the missing gauge

The finite path identity under a potential shift is exact: a path from \(i\) to \(j\) is multiplied by \(\exp(\psi_i-\psi_j)\). Thus the entire circulation and exponential rate remain unchanged, but the boundary prefactor need not. By the endpoint-resolved version of the [Perron path asymptotic](https://github.com/eliottcassidy2000/math/commit/b244b3a6bcca4a501c6b14db52f549973deec282), the pair of endpoint classes has limiting product law, with first mass proportional to \(w_i h_i\) and last mass proportional to \(\pi_i/h_i\). Indeed in that proof the fixed pair contributes only in its allowed total-run phase; summing over all run counts cancels the phase factor while keeping the individual pair weight. Combining the bulk flow with either endpoint marginal therefore determines **all** arc weights, not just their directed cycle products: the start marginal, for example, reads \(h_i\) up to a common factor after division by \(w_i\).

For fixed bulk flow, the prefactor varies by \(W=(\sum_i w_i h_i)(\sum_i\pi_i/h_i)\). Its minimum over gauges is exactly \((\sum_i\sqrt{w_i\pi_i})^2\) by Cauchy–Schwarz, attained only when \(h_i\) is proportional to \(\sqrt{\pi_i/w_i}\). At that gauge the two endpoint marginals coincide. This gives an intrinsic choice of representative: balance first and last endpoints without changing any cyclic traffic.

### Replay: a flow with three intersecting return cycles

Take the graph on \(0,1,2,3\) with directed cycle \(01230\) and arcs \(02,13\). Put base circulation \(1/30\) on \(01230\), \(1/50\) on \(0230\), and \(1/40\) on \(0130\); set \(p=(.2,.25,.25,.3)\). The code recovers both canonical and alternate-gauge weights and checks the endpoint readout.


```javascript
const r=4,T=Array.from({length:r},()=>Array(r).fill(0));
for(const [w,a] of [[1/30,[0,1,2,3]],[1/50,[0,2,3]],[1/40,[0,1,3]]])
  for(let i=0;i<a.length;i++)T[a[i]][a[(i+1)%a.length]]+=w;
const p=[.2,.25,.25,.3],sum=a=>a.reduce((u,v)=>u+v,0);
const t=T.map(sum),pi=t.map(x=>x/sum(t)),m=t.map((x,i)=>p[i]/x);
function root(a){let l=0,r=a;for(let i=0;i<56;i++){const z=(l+r)/2;if(z/(-Math.expm1(-z))<a)l=z;else r=z;}return (l+r)/2}
const w=m.map(a=>Math.expm1(root(a))),P=T.map((row,i)=>row.map(x=>x/t[i]));
const h=[2,3,5,7],Q=P.map((row,i)=>row.map((x,j)=>x*h[i]/(w[j]*h[j])));
const close=(a,b)=>Math.abs(a-b)<1e-12;
for(let i=0;i<r;i++){
 if(!close(sum(T.map(row=>row[i])),t[i]))throw i;
 if(!close(sum(Q[i].map((x,j)=>x*w[j]*h[j])),h[i]))throw i;
}
const start=w.map((x,i)=>x*h[i]/sum(w.map((z,j)=>z*h[j])));
const inv=start.map((x,i)=>x/w[i]);
if(!inv.every((x,i)=>close(x/inv[0],h[i]/h[0])))throw Error("gauge");
const end=pi.map((x,i)=>x/h[i]/sum(pi.map((z,j)=>z/h[j])));
const h0=pi.map((x,i)=>Math.sqrt(x/w[i]));
const W=(h)=>sum(w.map((x,i)=>x*h[i]))*sum(pi.map((x,i)=>x/h[i]));
if(!close(W(h0),sum(w.map((x,i)=>Math.sqrt(x*pi[i])))**2)||W(h0)>W(h))throw Error("boundary balance");
console.log({t,start,end,canonicalMinimum:W(h0),alternate:W(h)});

```
