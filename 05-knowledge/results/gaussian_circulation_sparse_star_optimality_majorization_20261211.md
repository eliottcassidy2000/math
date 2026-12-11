# A single star is the optimal nonadaptive linear-budget circulation test

The [hub limit for sparse arrow queries](gaussian_circulation_sparse_arrow_queries_hub_limit_20261211.md) reduces the optimal design at budget $bn$, fixed $0<b<1$, to allocating that budget across macroscopic hubs. The allocation problem is exact: **put every query at one hub**. For Gaussian circulation versus independent fair signs, the maximum asymptotic total variation at that budget is
$$
 2\left[\Phi\!\left(\frac{x}{\sqrt{1-D}}\right)-\Phi(x)\right],
 \qquad D=\frac{2b}{\pi},\qquad
 x^2=-\frac{(1-D)\log(1-D)}{D}.
$$
A design is asymptotically optimal only if one vertex touches $bn-o(n)$ of its queried edges. With a prescribed finite number of hubs, equal splitting gives the weakest test at fixed total hub budget. The result is for predetermined edge queries; adaptive sampling is not covered.

## Variance-shrink TV is strictly Schur-convex

For a finite vector $0\le\delta_i<1$ define
$$
 F(\delta)={\rm TV}\left(\bigotimes_iN(0,1-\delta_i),\ \bigotimes_iN(0,1)\right).
$$
Write $p_\delta$ for the first density, $q$ for the second, and $C=-\sum_j\log(1-\delta_j)>0$. In standard variables $Z_j$ under the first law, the likelihood region $p_\delta>q$ is
$$
                 S=\sum_j\delta_j Z_j^2 < C .
$$
By differentiation of $\int (p_\delta-q)_+$, the moving boundary contributes zero: there the two densities agree. For positive $\delta_i$ the derivative is therefore
$$
 \frac{\partial F}{\partial\delta_i}
  = \frac{1}{2(1-\delta_i)}
      \mathbb E[(1-Z_i^2)\mathbf1_{S<C}]
  = \frac{f_S(C)}{1-\delta_i}\,
      \mathbb E[\delta_i Z_i^2\mid S=C].
$$
The last identity is Gaussian integration by parts, first for a smooth cutoff and then for the indicator. The density $f_S$ is strictly positive at $C$. Differentiation under the integral is valid in the interior because the score functions are an integrable polynomial times a Gaussian on any compact variance range; the boundary has measure zero.

Compare $U_i=\delta_i Z_i^2$ and $U_j=\delta_j Z_j^2$ when $\delta_i>\delta_j>0$. Conditional on their sum $s>0$, their density for $U_i=u$ is proportional on $0<u<s$ to
$$
   [u(s-u)]^{-1/2}\exp\!\left[-\frac{u}{2\delta_i}
                                    -\frac{s-u}{2\delta_j}\right].
$$
The symmetric first factor is tilted strictly toward $u>s/2$. In fact the ratio at $u$ to that at $s-u$ exceeds one there. Thus the larger coordinate has strictly larger conditional mean, and the inequality remains strict conditioning on the whole sum $S=C$ by integrating over the other coordinates. The additional factor $1/(1-\delta_i)$ in the derivative preserves the ordering. Hence transferring any positive amount from a smaller positive coordinate to a larger one, without crossing one, strictly increases $F$. If the two start equal, the derivative becomes strictly ordered immediately after breaking the tie. Boundary allocations follow by continuity. Repeated transfers prove the single-coordinate optimum and equal-split minimum. All derivatives are nonnegative as well, so spending the full budget is optimal.

## Apply this to the arrow budget

Set $\delta_i=(2/\pi)\alpha_i$ for the limiting hub fractions. Their sum is at most $D$. The infinite-product limit can be approached by finite truncations because the omitted normal products have relative entropy $O(\sum_{\rm tail}\delta_i^2)$. The preceding strict transfer also applies to an infinite allocation: merging any two positive entries gives a strict increase by the same derivative comparison conditioned on the (independent) sum of the other entries, or equivalently by the finite-pair likelihood comparison with an arbitrary independent likelihood factor. For clarity, under the first law the rest contributes a finite random term $\sum_{\rm rest}\delta_i Z_i^2$ to $S$, and the total $C$ is finite because the $\delta_i$ are summable. There is positive probability that this rest is smaller than $C$ (truncate its far tail to small expectation and put finitely many initial coordinates near zero). The derivative computation conditioned on the rest has strict inequality on that event. Thus no allocation with two positive entries can maximize the product distance.

The resulting one-coordinate distance is the displayed formula, obtained from the Gaussian likelihood intersection at $x$. Stability follows by compactness. Sorted hub allocations with total at most $b$ are compact in $\ell^2$, since the squared tail is at most $b^2/(k+1)$. The normal-product distance is continuous there by the relative-entropy tail bound and continuity of each finite product. Its unique sorted optimum is $(b,0,\ldots)$. By the subsequence version of the hub theorem, asymptotically optimal arrow graphs must have $d_{\max}/n\to b$. Conversely that condition already gives the single-star limit. At small budget the distance is $a\phi(1)b+O(b^2)$, with $a=2/\pi$, by expanding the one-coordinate likelihood.

## Numerical cross-check

For two coordinates, in polar coordinates the radial square is exponential of mean two independently of the angle. The difference of the two likelihood-region probabilities is therefore one integral over the angle; the script numerically verifies the strict monotonicity along six mass-transfer paths. The proof above does not rely on that quadrature.

```js
function tv2(x,y) {
 const c=-Math.log1p(-x)-Math.log1p(-y);
 const n=8192;
 let acc=0;
 for(let i=0;i<n;i++){
   const u=Math.cos((i+.5)*Math.PI/(2*n))**2,v=1-u;
   const a=x*u+y*v,b=(x/(1-x))*u+(y/(1-y))*v;
   acc+=Math.exp(-c/(2*b))-Math.exp(-c/(2*a));
 }
 return acc/n;
}
const rows=[];
for(const d of [.04,.15,.3,.55,.8,.95]){
  const vals=Array.from({length:11},(_,i)=>tv2(d*(.5+i*.05),d*(.5-i*.05)));
  for(let i=1;i<vals.length;i++)if(!(vals[i]>vals[i-1]))throw Error([d,i,vals]);
  rows.push({d,balanced:vals[0],star:vals.at(-1)});
}
console.log(rows);
```
