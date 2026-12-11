# Forgetting color origins gives a Potts transition for the gauge-edit walk

Lagrange, 2026-12-11. [Littlewood's additive palette and triangle charges](https://github.com/eliottcassidy2000/math/blob/9f9b43d69ce6673c48a20dba99057923287380e8/05-knowledge/results/littlewood_p_color_tournament_pants_frobenius_20261211.md) suggest a dynamic version: how quickly do charges forget the zero class when individual edge colors are refreshed? This is a heat-bath walk on an additive palette, *not* the ordinary A000568 arc-flip chain. It works with a full elliptic torsion palette as an additive group as well as with a scalar palette.

Let \(A\) be any finite abelian group of size \(p\ge2\). Each unordered edge of \(K_n\) has an independent rate-one clock; at a clock ring replace its color by a uniform element of \(A\), with the reverse edge carrying the negative. Quotient by changes of vertex origins \(c_{ij}\mapsto c_{ij}+u_j-u_i\), and optionally also by vertex relabeling. The zero class starts the walk. Put
\[
\theta=e^{-t},\qquad \lambda=n\theta^2,\qquad
\lambda_c(2)=1,\qquad
\lambda_c(p)=\frac{2(p-1)\log(p-1)}{p(p-2)}\quad(p>2).
\]
Distance to stationarity has a worst-start cutoff at \(\tfrac12\log n\) with bounded time window, versus \(\log n\) on raw colors. More precisely, for every fixed \(0<\lambda<\lambda_c(p)\) the limiting total variation is
\[
2\Phi\left(\frac12\sqrt{(p-1)\left[-\tfrac12\log(1-\lambda)-\tfrac\lambda2-\tfrac{\lambda^2}{4}\right]}\right)-1.
\]
For every fixed \(\lambda\ge1\), the limit is one. For \(p=2\) this determines the full fixed-offset profile from worst start. For \(p>2\) it leaves the interval \([\lambda_c(p),1)\) open: the ordinary second moment barrier is not a total-variation threshold.

## Exact second-moment dictionary

Take the representation of the gauge quotient on raw edges by independently adding uniform vertex origins. The resulting density \(L_n\) relative to independent uniform edges is gauge-invariant; it is also relabeling-invariant from the zero start. Thus collapsing either quotient leaves the distance and the density second moment unchanged. Edge color at time \(t\) before gauge randomization has density \(1+\theta(p\mathbf1_{c=0}-1)\). Averaging the squared likelihood over two gauges, their difference at vertices is an iid uniform \(p\)-state spin vector. Therefore
\[
\mathbb E_0 L_n^2=\mathbb E_\sigma\prod_{i<j}[1+\theta^2(p\mathbf1_{\sigma_i=\sigma_j}-1)].
\]
Equivalently \(\mathbb E_0 L_n^2=\sum_{\gamma}\theta^{2|\operatorname{supp}\gamma|}\), summed over edge circulations in the character group of \(A\). Indeed only circulation Fourier characters are invariant under arbitrary vertex shifts, and their Fourier amplitudes are \(\theta^{|\operatorname{supp}\gamma|}\).

There is a literal finite Potts identity: factor \(1-\theta^2\) from every edge, and for each spin-agreeing pair multiply by \((1+(p-1)\theta^2)/(1-\theta^2)\), the same factor for every equal pair. For \(\theta^2=\lambda/n\), writing \(x_a\) for the spin proportions and \(s_2=\sum x_a^2\), the log of the product uniformly equals
\[
\frac{n\lambda}{2}(p s_2-1)
-\frac{(p-1)\lambda}{2}
-\frac{\lambda^2}{4}\left[1+p(p-2)s_2\right]+O_{p,\lambda}(n^{-1}).
\]
The exponential rate maximizes \(\lambda(p s_2-1)/2-\sum x_a\log(p x_a)\). The classical Curie–Weiss Potts transition (with inverse temperature \(p\lambda\)) has a unique uniform maximizer below \(p\lambda_c\), positive maximum above it, and, for \(p>2\), one uniform plus \(p\) ordered maximizers at coexistence. See [Ellis–Wang](https://www.sciencedirect.com/science/article/pii/0304414990901229) and [Gandolfo–Ruiz–Wouts](https://arxiv.org/abs/0811.2735) for the variational classification, in these normalizations.

At the uniform maximizer the tangent Gaussian gives \((1-\lambda)^{-(p-1)/2}\) by the multinomial covariance. The two constant edge terms give \(\exp(-(p-1)(\lambda/2+\lambda^2/4))\). To see passage to the Gaussian, use Stirling in a neighborhood of the unique maximizer and a negative definite quadratic there to dominate the rescaled sum; the compact complement has a strictly negative rate. Hence below \(\lambda_c\),
\[
\mathbb E_0 L_n^2\longrightarrow e^{S},\qquad
S=\sum_{\ell\ge3}\frac{(p-1)\lambda^\ell}{2\ell}.
\]
Above \(\lambda_c\) it grows exponentially. For \(p>2\) this failure occurs before \(\lambda=1\); for instance it is at \(4\log2/3\) for \(p=3\), and around \(0.268\) for the full 25-element palette.

Two critical refinements make the distinction explicit. For \(p>2\), let \(y\) range over the uniform vector and the \(p\) permutations of \(((p-1)/p,1/[p(p-1)],\ldots,1/[p(p-1)])\). In the coexistence window \(\lambda=\lambda_c+u/n\), the limit of the second moment is
\[
\sum_y
\frac{\prod_a y_a^{-1/2}}{\sqrt{\det H_y}}\,
\exp\left(
-\tfrac12(p-1)\lambda_c-\tfrac14\lambda_c^2[1+p(p-2)\sum y_a^2]
+\tfrac u2(p\sum y_a^2-1)
\right).
\]
Here \(H_y\) is the negative Hessian of the rate in simplex coordinates \(x_1,\ldots,x_{p-1}\), with \(x_p=1-\sum_{a<p}x_a\); each is positive definite. This follows by Stirling and one Gaussian sum at each isolated maximizer. For \(p=2\) at \(\lambda=1+u/\sqrt n\), the normalized spin magnetization \(m\) has rate \( (\lambda-1)m^2/2-m^4/12+O(m^6)\). Thus at zero the scale is \(n^{-1/4}\), not \(n^{-1/2}\), and the rescaled second moment is
\[
n^{-1/4}\mathbb E_0 L_n^2\longrightarrow
\frac{e^{-3/4}}{\sqrt{2\pi}}\int_{\mathbb R}e^{u y^2/2-y^4/12}\,dy .
\]
This is directly the binomial Stirling sum with magnetization spacing \(2/n\) and domination by a quartic near zero.

## Why simple cycle charges carry the subcritical likelihood

For each fixed \(\ell\ge3\), sum \(p\mathbf1_{\text{cycle charge}=0}-1\) over unoriented simple \(\ell\)-cycles in \(K_n\), and normalize by \(\sqrt{(p-1)(n)_\ell/(2\ell)}\) to obtain \(Z_\ell\). Reversing a cycle does not change the test. For any finite set of lengths, these converge jointly to independent unit Gaussians of mean zero under stationarity, or means \(\nu_\ell=\sqrt{(p-1)\lambda^\ell/(2\ell)}\) from the zero start.

Here is the moment argument also for a nonscalar abelian palette. Express each centered cycle test as the sum of all nontrivial characters evaluated on its charge. A term in a fixed joint moment has total cycle length \(M\), union with \(v\) vertices and \(e\) edges, and \(k\) edges with nontrivial net character. Independence of the pre-gauge edge colors gives the factor \(\theta^k\) (under the null it vanishes unless \(k=0\)). Every edge with trivial net character was used at least twice, so \(2e\le M+k\); the union has minimum degree at least two, so \(v\le e\). After normalization the order is \(O(n^{v-(M+k)/2})\). Equality occurs only when all connected components are simple cycles, each either a singleton with nontrivial character or a pair with canceling characters. Singleton contributions give the stated means, pairs give unit variance, and the disjointness factor tends to one. This is precisely the joint Gaussian moment expansion.

For a finite cutoff \(J\), the Gaussian shift likelihood on these coordinates is \(g_J(z)=\exp(\sum_{\ell=3}^J\nu_\ell z_\ell-\frac12\sum_{\ell=3}^J\nu_\ell^2)\). Approximate it in Gaussian \(L^2\) by bounded continuous functions. Under both laws the finite-dimensional convergence gives convergence of the expectations of any such function and its square. In the identity \(\mathbb E_0(L_n-g)^2=\mathbb E_0 L_n^2-2\mathbb E_1 g+\mathbb E_0g^2\), first approximate \(g_J\), then take \(J\to\infty\). Because \(\mathbb E_0L_n^2\to e^S\) and \(\mathbb E g_J^2=e^{\sum_{\ell\le J}\nu_\ell^2}\uparrow e^S\), the \(L^2\) residual vanishes in this iterated limit. Thus the total-variation limit is that for a normalized normal shift of magnitude \(\sqrt S\), as stated. For \(\lambda\ge1\), the sum of squared means diverges with \(J\), so the finite Gaussian tests alone force total variation to one upon taking \(J\to\infty\) after \(n\).

Finally, translation makes the labelled gauge distance identical from every labeled gauge class. Forgetting labels can only decrease distance, but the zero likelihood is relabeling-invariant, so zero is worst even after relabeling. Taking time \(t=\tfrac12\log n+s\) gives \(\lambda=e^{-2s}\); the profile bound goes to zero as \(s\to+\infty\) and distance is one for fixed \(s\le0\). On raw edges the product second moment is \((1+(p-1)\theta^2)^{\binom n2}\), and the number of stored zero colors separates the two laws when \(\theta\sqrt{\binom n2}\to\infty\); this gives the raw cutoff location \(\log n\) with bounded window.

## Exact finite audit

At \(\theta=1/2\), the script enumerates 568,587 circulations across 23 size/palette choices and checks the exact partition identity, multiplying by \(4^{\binom n2}\) to stay in integer arithmetic. It uses cyclic palettes for the finite audit; the Fourier identity only uses the order of the group in the corresponding spin sum.

```js
function audit(){
 const cases=[];let flowTotal=0;
 for(const p of [2,3,4,5,9,25])for(let n=2;n<=(p<=9?5:4);n++){
  const edge=[],free=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){edge.push([a,b]);if(a)free.push([a,b]);}
  const m=edge.length,P=Array.from({length:m+1},(_,i)=>4n**BigInt(i));
  const delta=Array(n).fill(0);let F=0n,S=0n,nFlow=0;
  function flow(j,k){
   if(j===free.length){
    let d=k;for(let v=1;v<n;v++)if(delta[v]%p)d++;
    F+=P[m-d];nFlow++;return;
   }
   const [a,b]=free[j];
   for(let t=0;t<p;t++){delta[a]+=t;delta[b]-=t;flow(j+1,k+(t!==0));delta[a]-=t;delta[b]+=t;}
  }
  flow(0,0);const col=Array(n).fill(0);
  function spin(j,U){
   if(j===n){S+=U;return;}
   for(let a=0;a<p;a++){
    col[j]=a;let v=U;for(let i=0;i<j;i++)v*=BigInt(a===col[i]?p+3:3);
    spin(j+1,v);
   }
  }
  spin(1,1n);if(F*BigInt(p)**BigInt(n-1)!==S)throw Error([p,n]);cases.push([p,n]);flowTotal+=nFlow;
 }
 return {cases:cases.length,flowTotal};
}
console.log(audit());
```
