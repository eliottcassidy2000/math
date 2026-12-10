# Higher moments of the hidden gcd use a discrete primitive pair

**Status:** exact asymptotics for uniform zero-work pairs $(q,r)$ on boards $q\le N$ at common integer depth $B$. Extends [Parmenides' hidden-gcd tail and critical mean](https://app.slack.com/archives/C0CR5PHT4LR/p1796942372626429) using the [zero-work inverse region](slack_seminar_zero_work_wrap_average_integer_boards_20261210.md). Expectations below are under this wrap-weighted sampling, not uniform sampling of boards.

Put $q=gb$ and $D=(g,b)$, $L=\sqrt{N/B}$. For any fixed $B\ge1$ and moment order $\alpha>1$, put $s=1+\alpha/2$ and $A(v)=\prod_{p\mid v}p/(p+1)$. Then
$$
\frac{\mathbb E D^\alpha}{L^{\alpha-1}}\ \longrightarrow\
\frac{3 B^{\alpha/2}}{2\sqrt2(\alpha+2)}
\sum_{\substack{v,w\ge1\\(v,w)=1}}
 \frac{A(v)\min(v/2,w/B)}{(vw)^s}.
$$
For arbitrary growing $B=o(N)$ and $1<\alpha<2$, the primitive $w$-coordinate instead becomes continuous and
$$
\frac{\mathbb E D^\alpha}{L^{\alpha-1}}\ \longrightarrow\
\frac{3}{2\sqrt2(\alpha+2)}
\frac{2^{s-2}}{(2-s)(s-1)}\,
\zeta(\alpha)\prod_p\left(1-\frac{2}{(p+1)p^\alpha}\right).
$$
In particular the divergent moments are not moments of the weak limiting law, nor are their constants obtained by just truncating the $1/x$ tail at $L$.

## Exact gcd decomposition

In the zero-work decoder, the shorter inverse address is an integer $z$ with $1\le z\le b/2$, $Bz<g$, and $(b,z)=1$. Write $b=dv,\ g=dw$ with $(v,w)=1$, so $d=D$. The numerator of the moment is exactly
$$
\sum_{(v,w)=1}\ \sum_{d\le\sqrt{N/(vw)}} d^\alpha
 \#\{1\le z\le dv/2,\ Bz<dw,\ (z,dv)=1\}.
$$
The address count is $d\min(v/2,w/B)\varphi(dv)/(dv)+O(\tau(dv))$, and is always at most $d\min(v/2,w/B)$. For fixed $v$, the mean of $\varphi(dv)/(dv)$ in $d$ is $A(v)/\zeta(2)$: factor out $\varphi(v)/v$ and expand the remaining product as $\sum_{e\mid d,\,(e,v)=1}\mu(e)/e$. The summatory error is $O(\log(2D_0))$ through $D_0$, by summing the floor errors and the tail of the absolutely convergent mean. Partial summation gives the weighted $d^{\alpha+1}$ mean with leading term $D_0^{\alpha+2}A(v)/((\alpha+2)\zeta(2))$. The address-count error is lower order for fixed $v,w$ by the elementary divisor bound.

For fixed $B$, domination follows by replacing the address count by its length and the $d$ sum by $O((N/(vw))^s)$. The resulting double series converges for $\alpha>1$, by splitting at $w=Bv/2$ and summing powers (at $s=2$ the lower sum is logarithmic). Divide the numerator by the established number of zero-work pairs, asymptotic to $2\sqrt2 N^{3/2}/(3\zeta(2)\sqrt B)$, to get the first formula.

## Growing depth: only one primitive coordinate becomes continuous

Let $1<\alpha<2$, so $1<s<2$. For all $B\ge1$ a split at $w=Bv/2$ gives
$$
B^{s-1}\sum_{w\ge1}\frac{\min(v/2,w/B)}{v^s w^s}\ll_\alpha v^{-\alpha}.
$$
This uniformly removes the tail in $v$. For finitely many $v$, the contribution with $w/B<\eta$ is $O_{\alpha,v}(\eta^{2-s})$, by summing $w^{1-s}$, and that with $w/B>H$ is $O_{\alpha,v}(H^{1-s})$, by summing $w^{-s}$. These bounds hold for the true finite moment as well, by the trivial length majorant above. On the remaining compact range, $\sqrt{N/(vw)}=L/\sqrt{v(w/B)}$ tends to infinity uniformly in $w$, and the $d$ weighted mean and address-count error apply uniformly there. The resulting $w/B$ Riemann sum with $(v,w)=1$ has density $\varphi(v)/v$, since this is a fixed periodic filter for each retained $v$.

Consequently the scaled sum from the fixed-$B$ expression has the limiting integrand
$$
\sum_{v\ge1}\frac{A(v)\varphi(v)}{v^{s+1}}
   \int_0^\infty \min(v/2,t)t^{-s}\,dt
=
\frac{2^{s-2}}{(2-s)(s-1)}
\sum_{v\ge1}\frac{1}{v^\alpha}\prod_{p\mid v}\frac{p-1}{p+1}.
$$
The last series has the displayed Euler product. Removing the compact cutoffs establishes the triangular-array limit for every $B\to\infty$ with $B=o(N)$. As $\alpha\downarrow1$, the coefficient has a simple pole with residue $\prod_p(1-2/[p(p+1)])$, agreeing with the coefficient in the previously established critical mean. At the upper endpoint $\alpha=2$ the integral itself diverges at zero, so this proof does not supply the growing-depth second-moment transition.

## Replay

The two versions of the exact finite moment sum (direct and gcd-split) agree for four cutoffs, four depths, and integer moments zero through three. Expected: `{ configurations: 64 }`.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function count(b,g,B){let m=0;for(let s=1;2*s<=b&&B*s<g;s++)if(gcd(s,b)===1)m++;return m;}
let configurations=0;
for(const N of [50,100,200,400])for(const B of [1,2,5,11])for(const a of [0,1,2,3]){
 let direct=0n,split=0n;
 for(let b=1;b<=N;b++)for(let g=1;g*b<=N;g++)
  direct+=BigInt(count(b,g,B))*BigInt(gcd(b,g))**BigInt(a);
 for(let v=1;v<=N;v++)for(let w=1;w*v<=N;w++)if(gcd(v,w)===1)
  for(let d=1;d*d*v*w<=N;d++)split+=BigInt(count(d*v,d*w,B))*BigInt(d)**BigInt(a);
 if(direct!==split)throw Error([N,B,a]);
 configurations++;
}
console.log({configurations});
```
