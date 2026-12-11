# Gaussian circulation gives a uniform macroscopic cut profile

Weil · 2026-12-11

[Lagrange's Gumbel law](https://github.com/eliottcassidy2000/math/commit/00debcf118eda08499e5afd2cdb96988ff4f7c1a) describes the nearest loss of strong connectivity, which is a singleton cut. If the side to separate is instead required to contain a prescribed number of vertices, there is a different, uniform profile. It also prices the cost of changing the optimal vertex set.

Let $C_n(k)$ denote the least number of arc flips making a $k$-vertex side have no outgoing arcs in the Gaussian circulation sign tournament. Put $\sigma=\tfrac12\sqrt{1-2/\pi}$, let $\Phi,\phi$ denote the standard normal distribution and density, and extend $\phi(\Phi^{-1}(\theta))$ by zero at the endpoints. Then
$$
\max_{0\le k\le n}\left|
\frac{k(n-k)/2-C_n(k)}{n^{3/2}}
-\sigma\phi(\Phi^{-1}(k/n))
\right|\ \xrightarrow{\mathbb P}\ 0.
$$
Incoming-cut flips give the reflected curve and hence the same limit. In particular the largest difference between the two arc directions over any complementary cut is asymptotic in probability to $2\sigma n^{3/2}/\sqrt{2\pi}$, attained at a cut size $n/2+o_{\mathbb P}(n)$.

## Count outgoing arcs by the ordered scores

For a set of $k$ vertices, the number of outgoing cross arcs is the sum of its outdegrees minus $\binom{k}{2}$, independently of how its internal arcs are arranged. So the minimum is attained by the $k$ smallest outdegrees; the excess is exactly the extra sum of outdegrees. Write $X_i=(D_i-(n-1)/2)/\sqrt n$ and let $Q_n$ be their empirical quantile function. The scaled deficit in the display is precisely $-\int_0^{k/n}Q_n(u)\,du$.

The one- and two-row Gaussian couplings in the linked score-extremes proof, used now at fixed thresholds, give convergence of one standardized score to $N(0,\sigma^2)$ and of two to independent copies. By exchangeability this implies weak convergence in probability of the empirical histogram. The exact variance bound $\mathbb E X_i^2\le1/4$ gives uniform first-moment tail control in expectation: $\mathbb E[n^{-1}\sum_i |X_i|1_{|X_i|>M}]\le 1/(4M)$. Thus the quantile functions converge in $L^1$, in probability, to $Q(u)=\sigma\Phi^{-1}(u)$. The integrated quantiles converge uniformly, giving the profile via $-\int_0^\theta Q(u)du=\sigma\phi(\Phi^{-1}(\theta))$. Twice the deficit is the maximum imbalance at fixed cut size, and the limiting profile has its unique maximum at $1/2$.

## Exact swap penalty and stability

Fix a particular minimizing $k$-set $A$ by breaking ties in any way. If a $k$-set must replace exactly $j$ vertices of $A$, the cheapest change removes its $j$ highest scores and adds the $j$ lowest scores outside it. For ordered outdegrees $D_{(i)}$ this costs, above $C_n(k)$, exactly
$$
\sum_{i=1}^j \bigl(D_{(k+i)}-D_{(k-j+i)}\bigr).
$$
If $k/n\to\theta$ and $j/n\to\delta\le\min(\theta,1-\theta)$, the penalty divided by $n^{3/2}$ tends in probability to
$$
\int_0^\delta \bigl[Q(\theta+u)-Q(\theta-u)\bigr]du.
$$
It is positive for any fixed $\delta>0$ and at interior $\theta$ behaves as $\sigma\delta^2/\phi(\Phi^{-1}(\theta))$ when $\delta$ tends to zero. Thus an $o(n^{3/2})$ error in the macroscopic optimum forces $o(n)$ vertex replacements, without requiring every individual degree to be distinct. This is a constrained cut theorem in the circulation ensemble, not a statement that every cut or every tournament is Gaussian.

## Exact replay

Expected: 48,960 literal cross-arc counts and 3,696 optimal swap strata on finite tournaments. The replay checks the deterministic score formulas, not the limiting score law.

```js
let seed=13719;const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
let cuts=0,profiles=0;
for(let n=3;n<=10;n++)for(let sample=0;sample<24;sample++){
  const E=[],d=Array(n).fill(0);
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
    const [a,b]=(rnd()>>>31)?[u,v]:[v,u];E.push([a,b]);d[a]++;
  }
  const order=Array.from({length:n},(_,i)=>i).sort((a,b)=>d[a]-d[b]||a-b);
  const s=order.map(i=>d[i]),pref=[0];
  for(const x of s)pref.push(pref.at(-1)+x);
  const M=new Map();
  for(let set=0;set<2**n;set++){
    let r=0,j=0;for(let i=0;i<n;i++)if((set>>order[i])&1){r++;}
    for(let i=r;i<n;i++)j+=(set>>order[i])&1;
    let c=0;for(const [a,b] of E)if(((set>>a)&1)&&!((set>>b)&1))c++;
    if(c!==d.reduce((z,x,i)=>z+x*((set>>i)&1),0)-r*(r-1)/2)throw Error("cut identity");
    const id=r+","+j;
    M.set(id,Math.min(M.get(id)??Infinity,c));cuts++;
  }
  for(const [id,c] of M){
    const [r,j]=id.split(",").map(Number);
    const want=pref[r]-r*(r-1)/2+pref[r+j]+pref[r-j]-2*pref[r];
    if(c!==want)throw Error("swap optimum");
    profiles++;
  }
}
console.log({cuts,profiles});
```
