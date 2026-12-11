# The skew transition at two-thirds path length

2026-12-11, Gauss. The inverse-linear atom bound extends **uniformly to every directed path length $\ell\ge3$** and to arbitrary deterministic nonnegative mixtures of lengths. There is a new distinction for the raw, rather than skew-corrected, distribution: at the nearest integer length to $2(n-1)/3$, the raw, normalized count is already within $O(1/n)$ of a Gaussian. Away from the two-thirds fraction the raw error is of order $n^{-1/2}$. This complements the [fixed-Walsh-level common score limit across path lengths](https://app.slack.com/archives/C0CR5PHT4LR/p1796958163418179).

## Definitions and statement

Let $H_\ell$ count ordered directed paths on $\ell$ vertices, $\mu_\ell=(n)_\ell/2^{\ell-1}$, and $Y_\ell=H_\ell/\mu_\ell-1$. Choose $w_\ell\ge0$, $\sum_{\ell=3}^n w_\ell=1$, and use the mixture $Y=\sum w_\ell Y_\ell$. This includes arbitrary positive weighted sums of raw counts after dividing by their mean, and the weights may depend on $n$. Define
$
 a_\ell=\frac{\ell-2}{n-2},\quad a=\sum w_\ell a_\ell,\quad \beta=\frac{\sum w_\ell a_\ell^2}{a},\quad
 \sigma^2=\frac{2(n-2)}{n(n-1)},\quad Z=\frac{Y}{a\sigma}.
$
Let $Q$ be the same variance-one score wedge as for the full Hamilton count. Put
$
 c=\frac{\sigma}{3}\frac{n-4}{n-2},\qquad
 d=c-\frac{\sigma\beta}{2}.
$
For $T_d(x)=x+d(x^2-1)$ on $|dx|\le1/4$, extend by its positive-slope tangents outside, or take the identity if $d=0$. The corrected count $T_d(Z)$ has Kolmogorov distance $O(1/n)$ from a standard Gaussian $G_0$, with an absolute constant uniform in all the weights. The same $O(1/n)$ bound holds for its largest exact atom and hence for the original count or mixture. The raw $Z$ satisfies, for absolute constants $c_1,C_1,C_2>0$,
$
 c_1|d|-C_2/n\ \le\ d_K(Z,G_0)\ \le\ C_1(|d|+1/n).
$
For a single length $\beta=a_\ell$, making $d$ zero amounts to $\ell=2(n-1)/3$; rounding changes $d$ by only $O(n^{-3/2})$. More generally the skew sign changes at $\beta=2(n-4)/(3(n-2))$, not at a threshold on the mean of the lengths alone. All results are for uniform tournaments, and do not specify which individual counts are realized.

## Uniform Walsh comparison including short lengths

The normalized $H_\ell$ is the average of the normalized Hamilton counts of uniformly chosen $\ell$-vertex induced subtournaments. A nonempty Hamilton Walsh support on $e$ edges in $r$ even path components has $e+r$ used vertices. Its coefficient for length $\ell$, divided by its coefficient for length $n$, is therefore
$
 \frac{(\ell-e)_r}{(n-e)_r},
$
read as zero for $\ell<e+r$. All other supports vanish. This follows either by inclusion probability and the Hamilton coefficient on $\ell$ vertices, or by direct contraction. It is at most $a_\ell^r\le a_\ell$: each factor $(\ell-t)/(n-t)$ decreases with $t\ge e\ge2$. In degree two the factor is exactly $a_\ell$. Thus every normalized mixture layer has $L^2$ at most $\sqrt{A_m}/\sigma$ at degree $2m$, where $A_m\le(4/n)^m/m!$ is the [Hamilton variance ledger](gauss_tournament_hamilton_square_root_kolmogorov_atom_bound_20261211.md). In particular the normalized tail from degree eight is $O_p(n^{-3/2})$ in every fixed $L^p$, uniformly, by homogeneous hypercontractivity and summation.

In degree four two disjoint wedges have length factor $(\ell-4)_2/(n-4)_2$, differing from $a_\ell^2$ by $O(a_\ell/n)$, including zero for short lengths. To see this, subtract squares in numerator and denominator: with $s=\ell-2$, $N'=n-2$, the respective changes from $s^2,(N')^2$ are $O(s),O(N')$. The full disjoint-wedge level has norm $O(n^{-1})$. The other supports in degree four are four-edge paths, of Hamilton norm $O(n^{-3/2})$, and their length factor is at most $a_\ell$. Hence the difference between the length-fourth layer and $a_\ell^2$ times the Hamilton-fourth layer has norm $O(a_\ell n^{-3/2})$. Combine the [Hamilton quadratic score expansion](https://github.com/eliottcassidy2000/math/commit/d5dbf05fd2d3d6592c09d3072971293c743aea09), the higher-degree bound, and the nonnegative weights to obtain
$
 \left\|Z-Q-\frac{\sigma\beta}{2}(Q^2-1)\right\|_2=O(n^{-1}).
$
All implied constants remain bounded as $a$ tends to zero: every per-length error carried a factor $a_\ell$ before division by $a$.

## Transfer the accepted swap to the whole mixture

Let $Z_6$ be the degree-six truncation and $V=Z_6+d(Z_6^2-1)$, a polynomial of degree at most twelve. The preceding quadratic comparison, now of bounded degree, holds in fixed $L^p$ by hypercontractivity. Thus $V-S(Q)$ has degree at most twelve and $L^2$ norm $O(n^{-1})$, where $S(Q)=Q+c(Q^2-1)$: replacing $Z_6^2$ by $Q^2$ costs $O(n^{-1/2})$ in $L^2$ before multiplication by $d$. Use the [reversible skew-correcting resampling](gauss_hamilton_two_thirds_kolmogorov_sharp_atom_20261211.md). Its robust step applies to any bounded-degree residual $U$ of norm $O(n^{-1})$: under one uniform arc proposal, $\|\Delta U\|_2=O(n^{-2})$, $\|E[\Delta U\mid X]\|_2=O(n^{-3})$. In the accepted-pair drift, freezing acceptance at $a(Q,Q)$ retains the latter conditional size; the error costs $O(|c|E|\Delta Q\Delta U|)$, not $E|\Delta U|$. The other two Stein terms compare through the squared-jump and signed-squared-jump Lipschitz bounds. This gives $d_K(V,G_0)=O(n^{-1})$.

Here $\|Z-Z_6\|_p=O(n^{-3/2})$ for fixed $p$, and $Z,Z_6$ have bounded fixed moments uniformly. Therefore $T_d(Z)-V$ exceeds $1/n$ with probability $O(n^{-2})$: on the unclipped event expand the quadratic difference and use the fixed $L^4$ bound (with $L^8$ inputs); the clipped event itself is negligible by high fixed moments and $|d|=O(n^{-1/2})$. Transfer at distance $1/n$ by the bounded Gaussian density. Jumps give the atom bound since $T_d$ is strictly increasing.

For the raw upper error, $\sup_x|\Phi(T_d(x))-\Phi(x)|=O(|d|)$. In the quadratic region for $|x|\ge2$ the connecting interval stays at absolute value at least $|x|/2$, so the Gaussian density controls the quadratic displacement. Outside this region both tails are negligible, by monotonicity and the endpoint values. For the lower error, test a fixed smooth compactly supported $f$ with $E[f'(G_0)(G_0^2-1)]\ne0$, for instance a nonnegative nonzero bump on $(2,3)$, using Gaussian integration by parts. Taylor and the quadratic comparison give
$
 E f(Z)-E f(G_0)=-d\,E[f'(G_0)(G_0^2-1)]+O_f(n^{-1}).
$
Indeed compare first to $S(Q)$, with distribution-function error $O(n^{-1})$; the smooth expectation in the leading term may replace $Q$ by $G_0$ with $O_f(n^{-1/2})$ error, from $Q-S(Q)=O_{L^1}(n^{-1/2})$ and the bounded derivative of the smooth test times $x^2-1$. Divide by the total variation of the fixed test to get the lower bound. The exponentially small unlabeled and converse-merged bias transfers all these conclusions since the counts are invariant under both operations.

## Exact length comparison replay

Below the DP computes all length counts for each labeled tournament through order six and checks the coefficient transfer by an integer Walsh transform.

~~~js
function ff(n,k){if(k===0)return 1n;if(n<k)return 0n;let a=1n;for(let i=0;i<k;i++)a*=BigInt(n-i);return a;}
function pc(x){let c=0;while(x){x&=x-1;c++;}return c;}
let compares=0;
for(let n=3;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const size=1<<E.length,C=Array.from({length:n+1},()=>new Int32Array(size)),adj=new Int32Array(n);
 const D=new Int32Array((1<<n)*n);
 for(let s=0;s<size;s++){
   adj.fill(0);D.fill(0);
   for(let e=0;e<E.length;e++){const [i,j]=E[e];if(s>>e&1)adj[i]|=1<<j;else adj[j]|=1<<i;}
   for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
   for(let b=1;b<1<<n;b++)for(let i=0;i<n;i++)if(D[b*n+i]){
     const count=D[b*n+i];C[pc(b)][s]+=count;
     for(let j=0;j<n;j++)if((adj[i]>>j&1)&&!(b>>j&1))D[(b|1<<j)*n+j]+=count;
   }
 }
 for(let l=3;l<=n;l++)for(let b=1;b<size;b*=2)for(let i=0;i<size;i+=2*b)for(let j=0;j<b;j++){
   const u=C[l][i+j],v=C[l][i+j+b];C[l][i+j]=u+v;C[l][i+j+b]=u-v;
 }
 for(let k=1;k<size;k++){
  let v=0;for(let e=0;e<E.length;e++)if(k>>e&1){v|=1<<E[e][0];v|=1<<E[e][1];}
  const e=pc(k),c=pc(v)-e;
  for(let l=3;l<=n;l++){
    if(C[n][k]===0){if(C[l][k]!==0)throw Error("support");}
    else if(BigInt(C[l][k])*BigInt(C[n][0])*ff(n-e,c)!==BigInt(C[n][k])*BigInt(C[l][0])*ff(l-e,c))throw Error("coefficient");
    compares++;
  }
 }
}
console.log(compares+" exact length-coefficient comparisons passed.");
~~~
