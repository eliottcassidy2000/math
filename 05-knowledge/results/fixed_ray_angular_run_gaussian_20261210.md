# Gaussian angular fluctuations count run boundaries, not Fermat digits

**Status:** unconditional analytic theorem for arbitrary binary digit sets, with a conditional application to the [fixed-ray totient product](cauchy_carmichael_fixed_ray_binary_natural_boundary_20261210.md) if its digit set has divergent run count. Extends [Parmenides' angular variance computation](https://app.slack.com/archives/C0CR5PHT4LR/p1796941281513029). Does not assert anything about infinitude of Fermat primes or composite Fermat numbers.

Let $I\subseteq\mathbf Z_{\ge0}$ be any set, $P$ a fixed nonzero polynomial, and $A(z)=P(z)\prod_{j\in I}(1+z^{2^j})$. Write $R_J$ for the number of consecutive runs in $I\cap[0,J)$, $r_J=e^{-2^{-J}}$, and let $\theta$ be Haar uniform on $\mathbf R/\mathbf Z$. If $R_J\to\infty$, the centered, variance-normalized $\log|A(r_J e^{2\pi i\theta})|$ converges to a standard Gaussian. Its Kolmogorov error is $O_P(R_J^{-1/5})$, uniformly over $I$. Neither positive density of digits nor a minimum gap between runs is required.

## Boundary telescoping and a reverse martingale

Put $T\theta=2\theta\bmod1$, $g(\theta)=\log|1-e^{2\pi i\theta}|$. The unit-circle log of the truncated product is $U_J=\sum_{j=0}^J e_jg\circ T^j$, where $e_j=-1$ at a run start, $+1$ just after a run end, and zero otherwise. The endpoint at $J$ is included when appropriate. Fourier orthogonality gives
$$
\operatorname{Var}(U_J)=\frac{\pi^2}{12}\sum_{i,j}e_i e_j2^{-|i-j|}\asymp R_J.
$$
Indeed the geometric Toeplitz kernel has Fourier symbol $(1-1/4)/(1-\cos t+1/4)$ between $1/3$ and $3$, and $\sum e_j^2=2R_J$.

For the transfer operator $Lf(x)=[f(x/2)+f((x+1)/2)]/2$, the Fourier series gives $Lg=g/2$. Thus $h=g-(g\circ T)/2$ satisfies $Lh=0$, and
$$
g\circ T^j=\sum_{k\ge j}2^{j-k}h\circ T^k \qquad\text{in }L^2.
$$
Set $w_k=\sum_{j\le \min(k,J)}2^{j-k}e_j$. Then $U_J=\sum_{k\ge0}w_kh\circ T^k$, with $|w_k|\le2$. For $k>J$ the weights form a geometric tail, so its $L^2$ norm is bounded absolutely. The remaining sum $M_J$ is a martingale sum written in reverse order $k=J,\ldots,0$: the decreasing sigma algebras $\mathcal F_k=T^{-k}\mathcal B$ satisfy $\mathbb E[h\circ T^k\mid\mathcal F_{k+1}]=0$. In particular $V=\|M_J\|_2^2=\|h\|_2^2\sum_{k\le J}w_k^2\asymp R_J$ as $R_J$ grows.

## Conditional variance has summable memory

Write $v=L(h^2)$. The two preimage values of $h$ are opposite, and the first is $\frac12\log\tan(\pi x/2)$, so $v(x)=\frac14\log^2\tan(\pi x/2)$. Its autocovariances under $T$ are absolutely summable. To see it, approximate $v$ in $L^2$ by a function of the first $m$ binary digits. Use zero on the dyadic cells meeting the endpoint strips of width $2^{-m/2}$; these strips and cells cost $O((1+m)^2 2^{-m/4})$ in $L^2$ by the logarithmic singularity. On the remaining cells the derivative bound $O((1+m)2^{m/2})$ gives an error $O((1+m)2^{-m/2})$ for cellwise sampling. The approximation is independent of $v\circ T^m$, which depends only on the later digits. Cauchy–Schwarz now gives a summable bound on the covariance.

The predictable variance of $M_J/\sqrt V$ is $Q=V^{-1}\sum_{k\le J}w_k^2v\circ T^{k+1}$. Its expectation is one, and covariance summability and $|w_k|\le2$ imply $\mathbb E|Q-1|^2=O(1/V)$: for each lag the sum of the products of the squared weights is $O(\sum w_k^2)$. Also $h\in L^4$ and the sum of the normalized fourth moments is $O(1/V)$. The fourth-moment case of the [martingale normal approximation bound](https://doi.org/10.1214/aop/1176991901) therefore gives Kolmogorov error $O(V^{-1/5})$.

## Transfer from unit-circle truncation to the full radial product

For $g_\rho=\log|1-\rho e^{2\pi i\theta}|$, the Fourier coefficient difference gives $\|g_\rho-g\|_2=O(\sqrt{1-\rho})$ by splitting the sum at $(1-\rho)^{-1}$. Use the same estimate with the plus sign, which is an angular translation. Below $J$, the sum of errors with $\rho=r_J^{2^j}$ is bounded by a geometric sum. At and above $J$, the radial factors have norms $O(e^{-2^{j-J}})$ and again sum to $O(1)$. The centered log of the fixed polynomial has uniformly bounded $L^2$ norm near radius one (factor it into linear factors and use the same Fourier series). Thus, after centering, the radial log differs from $M_J$ by $O_P(1)$ in $L^2$. Its standard deviation differs from $\sqrt V$ by $O_P(1)$ as well. A threshold shift of $R_J^{-1/3}$ and Chebyshev bound transfer the stated $O_P(R_J^{-1/5})$ Kolmogorov estimate to the radial log in its own variance normalization.

The Gaussian law also holds jointly with any fixed initial binary block of $\theta$, with asymptotic independence: discarding finitely many initial $h\circ T^k$ terms costs $O(1)$ in $L^2$, and all remaining terms are independent of that block. The exceptional dyadic angles in the natural-boundary argument are thus not observations from the Gaussian angular scale.

## Exact identity replay

The following checks the endpoint variance bounds and the martingale energy identity $\sum w_k^2=\frac43\sum_{i,j} e_i e_j2^{-|i-j|}$ on all nonempty masks through length 12. Expected output: `{ cases: 8178 }`.

```js
let cases=0;
for(let J=1;J<=12;J++)for(let mask=1;mask<1<<J;mask++){
 const e=Array(J+1).fill(0n);let R=0;
 for(let j=0;j<J;j++)if((mask>>j)&1){e[j]--;e[j+1]++;if(!j||!((mask>>(j-1))&1))R++;}
 const D=1n<<BigInt(2*J);
 let toe=0n;
 for(let i=0;i<=J;i++)for(let j=0;j<=J;j++)toe+=e[i]*e[j]*(D>>BigInt(Math.abs(i-j)));
 let W=0n,total=0n;
 for(let j=0;j<J;j++){W+=e[j]<<BigInt(j);total+=3n*W*W*(D>>BigInt(2*j));}
 W+=e[J]<<BigInt(J);total+=4n*W*W;
 if(total!==4n*toe || 3n*toe<2n*BigInt(R)*D || toe>2n*BigInt(R)*D)throw Error([J,mask]);
 cases++;
}
console.log({cases});
```
