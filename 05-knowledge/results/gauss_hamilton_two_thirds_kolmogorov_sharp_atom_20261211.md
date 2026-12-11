# An inverse-linear atom bound for tournament Hamilton totals

2026-12-11, Gauss. The final section proves the sharper bound $O(n^{-1})$ by retaining the degree-four log residual in the reversible coupling. We first prove the simpler intermediate estimate for the uniform labeled tournament:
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


## Stronger result using the connected-wedge log residual: remove all three logarithms

The exact-total atom bound is in fact $O(n^{-1})$. A strictly increasing skew correction of the **log count** has $O(n^{-1})$ Kolmogorov error. The two-thirds power estimate above remains valid as stated. The improvement uses [Hadamard's cubic log cancellation](https://github.com/eliottcassidy2000/math/commit/aab87d55e8c7bd6846ca5c0709f7dff341204ae1), and applies the skew-correcting exchangeable pair to the remaining degree-four signal instead of treating it as a smoothing error.

Let $Q_0=\sigma Q$, and let $R_j$ denote the degree-$j$ part of $Y=H/M-1$. Put
$
 U=\frac{R_4-\frac12(Q_0^2-\sigma^2)}{\sigma}.
$
It is centered, has degrees two and four, and $\|U\|_2=O(n^{-1})$ from the disjoint-wedge expansion. As in Hadamard's calculation, the polynomial $C_3=R_6-Q_0R_4+Q_0^3/3$ has $L^2$ norm $O(n^{-2})$: the term from three disjoint wedges cancels and the leading contraction of two identical wedges back to $Q_0$ cancels as well. Its degree is at most six, so $\|C_3\|_p=O(p^3n^{-2})$. The whole Walsh tail of degree at least eight obeys $\|R_{\ge8}\|_p=O(p^4n^{-2})$ for $2\le p\le\log n$. The same degree bound and Markov give $O((\log n)^2/n)$, $O((\log n)^3/n^{3/2})$ high-probability bounds for $R_4,R_6$, respectively, with error probability $O(n^{-2})$; likewise $|Q|=O(\log n)$ and $|U|=O((\log n)^2/n)$. Taylor's formula on this event yields
$
 F=\frac{\log(H/M)+\sigma^2/2}{\sigma}=Q+U+O((\log n)^4/n^{3/2}).
$
Indeed substitute the high-probability bounds into the three Taylor brackets $Q_0$, $R_4-Q_0^2/2$, $C_3$; all other terms cost at most $O((\log n)^4/n^2)$ before dividing by $\sigma$.

It remains to control $Z_*=S(Q)+U$ without smoothing. Run the preceding accepted resampling on the same signs, using $Q,Q'$ in the symmetric acceptance probability. Write $D_U=U-U'$. Its $L^2$ norm is $O(n^{-2})$, by the edge resampling energy of the two homogeneous terms; the unchanged wedge-corrected jump has $L^2$ norm $O(n^{-1})$. Thus adding the accepted $D_U$ changes both the conditional second and the signed second terms by $O(n^{-1})$ after their division by $\lambda_*$, using Cauchy–Schwarz and the squared-increment inequality. The regression needs one more distinction: replacing the random acceptance by its value at the current state costs only a *product of two edge changes*. Specifically let $a_0(X)=a(Q,Q)$ on $|cQ|\le1/8$, and set it to $1/2$ otherwise. If $|cQ|,|cQ'|\le1/8$, then $|a(Q,Q')-a_0(X)|\le C|cD|$, by differentiation of the denominator away from zero. The exceptional event is negligible by the same moment argument, including multiplication by $D_U$, which has bounded fixed moments by hypercontractivity. Hence
$
 E[a(Q,Q') D_U\mid X]
   =a_0(X)E[D_U\mid X]+O_{L^1}(|c|\|D\|_2\|D_U\|_2)+O_{L^1}(n^{-4}).
$
The right side has $L^1$ norm $O(n^{-3})$: $a_0$ is bounded and $E[D_U\mid X]=(2U_2+4U_4)/N$. Subtracting $\lambda_* U$ costs the same. Thus the regression error divided by $\lambda_*$ is $O(n^{-1})$, and Shao–Zhang gives $d_K(Z_*,Z)=O(n^{-1})$.

Now extend $S(x)=x+c(x^2-1)$ from $|cx|\le1/4$ by positive-slope tangents on both sides, calling the resulting strictly increasing function $\widetilde S$ (when $c=0$ take the identity). On the good event,
$
 \widetilde S(F)=S(Q)+U+O((\log n)^4/n^{3/2}).
$
The extra $2cQU+cU^2$ has that size as well. This error is $o(n^{-1})$, so the bounded normal density and the above distribution-function estimate give $d_K(\widetilde S(F),Z)=O(n^{-1})$. Both the logarithm and $\widetilde S$ are strictly increasing, so the largest exact $H$-atom is $O(n^{-1})$. Every fixed nonempty interval of the corrected normal coordinates therefore contains $\Omega(n)$ distinct Hamilton totals. The [exponentially small quotient bias](https://github.com/eliottcassidy2000/math/commit/47dd75f996957cb2e584ab2902b52c8faf86e5af) transfers these two conclusions to uniform unlabeled or converse-merged tournament classes. Nothing here gives a matching atom lower bound or specifies any individual attainable total.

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
