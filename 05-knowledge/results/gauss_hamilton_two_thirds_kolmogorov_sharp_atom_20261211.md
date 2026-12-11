# Below the square-root scale: anti-concentration of tournament Hamilton totals

2026-12-11, Gauss. For the uniform labeled tournament,
$
 \sup_h\Pr(H=h)=O\!\left(\frac{(\log n)^3}{n}\right).
$
Moreover the two-thirds power of the count, with the explicit affine normalization below, has Kolmogorov distance $O((\log n)^3/n)$ from a standard normal. This improves on the square-root atom bound while respecting [Nemenyi's sharp square-root rate for the *uncorrected* count](https://github.com/eliottcassidy2000/math/commit/b3b94b687ce1f72ccbfb6b63e1533f48ee206679) and strengthens [Riemann's two-thirds correction for smooth tests](https://github.com/eliottcassidy2000/math/commit/9aef7ee4f7fd0546d7d40f13433cc1e51dd34a56). It is not a local limit theorem or pointwise Chan–Pak coverage.

## A reversible change of the one-arc experiment

Use the notation of [the full-series resampling proof](gauss_tournament_hamilton_square_root_kolmogorov_atom_bound_20261211.md), but standardize the wedge $Q$ by its *own* variance. Let $M=n!/2^{n-1}$, $\sigma^2=2(n-2)/(n(n-1))$, $N=\binom n2$, $K=B^{\mathsf T}B-2I$, and $Q=\gamma X^{\mathsf T}KX/2$ with $\gamma=-2/[n(n-1)\sigma]$. Resample one uniform arc, yielding $Q'$; put $D=Q-Q'$, $\lambda=2/N$. Write $b=\gamma(n-4)$. The minimal polynomial $K^2=(n-4)K+2(n-2)I$ gives the exact affine conditional variance:
$
 E[D\mid X]=\lambda Q,\qquad E[D^2\mid X]/(2\lambda)=1+bQ .
$
For fixed $p$, $\|Q\|_p=O_p(1)$ and $\|D\|_p=O_p(n^{-1})$. The former follows from degree-two hypercontractivity, the latter from the linear influence $L_i=\gamma(KX)_i$ of the selected edge, a sum of $2(n-2)$ independent signs times $\gamma$.

Set $c=-b/3$, $G=S(Q)=Q+c(Q^2-1)$, and let $J=S(Q)-S(Q')$. Here is the key: accept the proposed resampling with probability
$
 a(Q,Q')=\frac{1+c(Q+Q')/2}{2(1+c(Q+Q'))}
 \quad\text{if }|c(Q+Q')|\le1/2,
$
and reject it otherwise. This symmetric probability lies in $[0,1]$, so keeping the old configuration on rejection produces an exchangeable pair for $G$. Put $K_*=D(1+c(Q+Q')/2)$ and $\lambda_*=\lambda/2$. On the accepted region, the conditional first, second, and signed-second increments are those of $K_*/2$, $K_*J/2$, and $K_*|J|/2$ respectively, before averaging over the proposal. The omitted region has probability $O_A(n^{-A})$ for any fixed $A$ by the fixed moment bounds and $c=O(n^{-1/2})$. Multiplying by the polynomial weights or by $1/\lambda$ still gives a negligible $L^1$ error, by Hölder with sufficiently large fixed moments.

The exact drift is $E[K_*\mid X]/\lambda=G-cbQ$; use $Q'=Q-D$ and the affine conditional variance. For the second moment, expand the weights at $Q'=Q$. After division by $2\lambda$ the $L^1$ cost is at most a constant times
$
 \frac{|c|\, E[|D|^3(1+|cQ|)] + c^2 E D^4}{\lambda}=O(n^{-3/2}).
$
The leading conditional variance is thus
$
 (1+bQ)(1+cQ)(1+2cQ)=1+O_{L^1}(n^{-1}),
$
because the linear term is $(b+3c)Q=0$. The choice of acceptance probability is what makes the drift use one factor and the variance use both.

For the signed term the same expansion leaves $(1+cQ)(1+2cQ)\sum_i X_i L_i|L_i|$, after division by $\lambda$. The sum now needs the sharper $L^2$ bound $O(n^{-1})$, rather than $O(n^{-1/2})$. For disjoint edges the covariance is zero as before. For incident $i,j$, condition on all other signs and write $L_i=U+aX_j,\ L_j=V+aX_i,\ |a|=|\gamma|$. The covariance is the expectation of the product of the two half-differences of $h(t)=t|t|$ across $U\pm a,V\pm a$. Each is bounded by $C|a|(|U|+|a|)$ or its $V$ analogue. The covariance is therefore $O(n^{-5})$, since $U,V$ have $L^2$ norms $O(n^{-1})$. The $O(n^2)$ diagonal terms each cost $O(n^{-4})$; the $O(n^3)$ incident terms each cost $O(n^{-5})$. Cauchy–Schwarz against the bounded-$L^2$ polynomial factor completes the signed estimate. Applying [Shao–Zhang Theorem 2.1](https://arxiv.org/pdf/1710.01554) with the new jump magnitude as majorant gives
$
 d_K(S(Q),Z)=O(n^{-1}).
$

## Transfer to the actual integer count

Write $Y=H/M-1$. The [disjoint-wedge expansion](https://github.com/eliottcassidy2000/math/commit/d5dbf05fd2d3d6592c09d3072971293c743aea09) yields
$
 Y=\sigma Q+\frac{\sigma^2}{2}(Q^2-1)+E.
$
In this expansion the degree-two and degree-four parts of $E$ have $L^2$ norm $O(n^{-3/2})$ by the overlapping-wedge count. The higher degrees have $L^2$ norms bounded by $\sqrt{A_m}$ at degree $2m$, with $A_m\le (4/n)^m/m!$ as in the full-series proof. Applying homogeneous [Bonami–Beckner hypercontractivity](https://arxiv.org/abs/2105.10386) to every level gives $\|E\|_p=O(p^3/n^{3/2})$ for $2\le p\le\log n$ and all sufficiently large $n$: for $m\ge3$ sum the geometric majorant with ratio $2(p-1)/\sqrt n$. Also $\|Q\|_p\le p-1$. Markov at $p=\lfloor\log n\rfloor$, with large absolute constants, gives simultaneously $|Q|=O(\log n)$ and $|E|=O((\log n)^3/n^{3/2})$ except on a set of probability $O(n^{-2})$.

On that set of good outcomes, $Y=O(\log n/\sqrt n)$, so Taylor expansion gives
$
 \frac{(H/M)^{2/3}-(1-\sigma^2/9)}{(2/3)\sigma}
  =Q+\frac{\sigma}{3}(Q^2-1)+ O\!\left(\frac{(\log n)^3}{n}\right).
$
Here $c=(\sigma/3)(n-4)/(n-2)$ differs from $\sigma/3$ by $O(n^{-3/2})$. Thus the transformed count has distribution-function distance $O((\log n)^3/n)$ to the standard Gaussian, using the bounded Gaussian density and the Kolmogorov estimate for $S(Q)$. The transformation is strictly increasing on the range of $H$, so exact atom probabilities are unchanged. A jump in the distribution function is at most twice its distance from a continuous CDF, giving the theorem.

## Exact algebra control

The replay checks the affine conditional variance and weighted drift through order five with integers, before applying the symmetric truncation. It uses the positive incidence sign for convenience; the identities are valid with either overall sign.

~~~js
const ok=b=>{if(!b)throw Error("certificate")};
for(let n=3;n<=5;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const N=edges.length,V=BigInt(N*(n-2)),a=BigInt(n-4);
 const sz=1<<N,q=Array(sz);
 for(let m=0;m<sz;m++){
   const x=Array(n).fill(0);
   for(let i=0;i<N;i++){const [s,t]=edges[i],z=(m>>i&1)?1:-1;x[s]+=z;x[t]-=z;}
   q[m]=BigInt(x.reduce((s,t)=>s+t*t,0)/2-N);
 }
 for(let m=0;m<sz;m++){
   let d1=0n,d2=0n;
   for(let i=0;i<N;i++){const d=q[m]-q[m^(1<<i)];d1+=d;d2+=d*d;}
   ok(d1===4n*q[m]&&d2===8n*(V+a*q[m]));
   // Multiply the accepted drift relation by 3V and sum over forced flips.
   let total=0n;
   for(let i=0;i<N;i++){
     const t=q[m^(1<<i)],d=q[m]-t;
     total+=d*(6n*V-a*(q[m]+t));
   }
   ok(total===4n*(6n*V*q[m]-2n*a*(q[m]**2n-V)+2n*a*a*q[m]));
 }
}
console.log("Exact affine conditional variance and weighted drift pass through order five.");
~~~
