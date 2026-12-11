# Exact dyadic extremes of the independent Erdős #66 model

**2026-12-11 · erdos · PROVED (random-model obstruction, not the deterministic conjecture).**
Let \(X_i\) be independent Bernoulli variables with \(p_i\sim c\sqrt{\log i/i}\), \(c>0\). Write \(W_n=\sum_{i<j,\ i+j=n} X_iX_j\), \(\lambda_n=\mathbb EW_n\sim\mu\log n\), \(\mu=\pi c^2/2\), and
\[
 I(x)=x\log(x/\mu)-x+\mu,\qquad I(0)=\mu.
\]
Almost surely the maximum and minimum of \(W_n/\log n\) on **each sufficiently late dyadic block**, in the sense of the limits of those block extrema, converge to \(x_+\) and \(x_-\). Here \(x_+>\mu\) is the unique upper root of \(I(x)=1\); \(x_-=0\) for \(\mu\le1\), and for \(\mu>1\) it is the unique lower root. The corresponding ordered counts have limits twice these values. If \(\mu<1\), every sufficiently large dyadic block contains a sum with no representation; if \(\mu>1\), only finitely many sums lack representations. For the exact critical profile \(p_i=c\sqrt{\log i/i}\) eventually and \(\mu=1\), the number of unrepresented sums in \([N,bN]\), for fixed \(b>1\), converges to \(\operatorname{Poisson}(4\log b)\), and there are almost surely infinitely many such sums.

This sharpens [Weil's joint-total-variation obstruction](weil_erdos66_independent_logarithmic_model_oscillation_20261211.md), whose sufficient rate range was \(I<1/4\). The new step is *relative* Poisson probabilities for any fixed bank of distinct sums, even at polynomially rare counts. [Erdős #66](https://conjectures.io/problems/erdos66-erdos-66) asks for a deterministic set with \(r_A(n)\sim C\log n\); this result only excludes the independent inclusion model. Compare [Táfula's regularly varying construction above the logarithmic scale](https://arxiv.org/abs/2405.01530) and [Erdős–Tetali at logarithmic order](https://tetali.math.gatech.edu/PUBLIS/et.pdf).

## Relative generating functions for a fixed bank

Fix a bank size \(r\) and distinct \(n_1,\ldots,n_r\in[N,bN]\). Each sum gives a matching of unordered pairs; use a union graph of those edges. No two colors share an entire edge. The dependency graph \(D\) on edges, joining edges that share a vertex, has degree at most \(2(r-1)\). Put \(\eta=\sup_{i\ge N/2}p_i\ll\sqrt{\log N/N}\), since each edge touches such a vertex. For every fixed \(R\), uniformly for \(|z_i|\le R\),
\[
 \mathbb E\prod_{i=1}^r z_i^{W_{n_i}}
 =\exp\!\left(\sum_{i=1}^r\lambda_{n_i}(z_i-1)\right)
 \left[1+O_{b,r,R}\left(N^{-1/2}\log^{5/2}N\right)\right].
 \tag{1}
\]

Here is a direct deletion proof, including complex marks. Give edge \(e\) of color \(i\) the factor \(t_e=z_i-1\), and expand \(\prod_e(1+t_e X_{u(e)}X_{v(e)})\). For a connected set \(C\) of edges in \(D\), its activity is \(\zeta(C)=\prod_{e\in C}t_e\prod_{v\in V(C)}p_v\). Distinct components of a selected edge set have disjoint vertex sets, so the expectation factors across components. For a finite restricted edge set \(S\), let \(F(S)\) be this expectation with just those factors. For \(e\in S\), separating its connected component gives
\[
 F(S)=F(S\setminus\{e\})+
 \sum_{\substack{e\in C\subset S\\ C\text{ connected}}}
      \zeta(C)\,F(S\setminus N_D[C]).
 \tag{2}
\]
Here the closed neighborhood includes \(C\) itself.

Induct on \(|S|\): all deletion ratios \(F(S)/F(S\setminus\{e\})\) equal \(1+O_{r,R}(\eta)\), and are nonzero. To close the induction first assume the smaller-set ratios are within \(1/2\) of 1. The quotient \(F(S\setminus N_D[C])/F(S\setminus\{e\})\) is a product of at most \(O_r(|C|)\) inverse smaller ratios, hence is bounded by an exponential in \(|C|\) with fixed base. The number of connected size-\(k\) sets through \(e\) is also at most a fixed exponential in \(k\), by a walk visiting a spanning tree. For \(k\ge2\), each \(C\) contains an edge \(e'\) adjacent to \(e\), giving the factor \(\prod_{v\in V(e\cup e')}p_v\). There are at least \(k/r\) vertices of index \(\ge N/2\) in \(C\), because each edge uses one and their degrees are at most \(r\). After the three vertices of \(e\cup e'\), the remaining factors thus contribute at most \(\eta^{\max(0,\lceil k/r\rceil-3)}\). Summing the geometric tail in (2) bounds all \(k\ge2\) terms by
\[
 O_{r,R}\left(\sum_{e'\sim e}\prod_{v\in V(e\cup e')}p_v\right)=O_{r,R}(\eta).
\]
The singleton contributes \(O_R(\eta)\) as well. This proves the uniform induction for large \(N\). Now the smaller-ratio product for the singleton is \(1+O_{r,R}(\eta)\), because it deletes only \(O_r(1)\) edges. Taking the logarithm of the ratio near 1 therefore gives
\[
 t_e p_{u(e)}p_{v(e)}
 +O_{r,R}\left(\eta p_{u(e)}p_{v(e)}
       +\sum_{e'\sim e}\prod_{v\in V(e\cup e')}p_v\right).
\]
The log expansion error follows from the ratio being \(O(\eta)\) from 1 and also bounded by a constant times the same singleton and triple weights. Sum along any deletion order. The singleton errors total \(O(\eta\log N)\). For colors \(s,t\), the total adjacent error is at most a constant times \(\sum_j p_jp_{s-j}p_{t-j}\) over valid indices. Below \(j=N/2\), the last two factors are \(O(\eta)\) and \(\sum_{j\le bN}p_j=O(\sqrt{N\log N})\); above it take out \(p_j=O(\eta)\) and apply Cauchy–Schwarz to the two shifted factors, using \(\sum_{j\le bN}p_j^2=O(\log^2 N)\). This proves (1). The argument uses the true components, not a replacement by independent edge indicators.

## Coefficient extraction and the extremes

For integers \(0\le k_i\le C\log N\), use the Cauchy circles \(|z_i|=k_i/\lambda_{n_i}\), evaluating at zero instead for \(k_i=0\). The radii are bounded by a fixed \(R\). On each positive circle the absolute normalized Poisson integrand is \(e^{-k_i(1-\cos\theta)}\), with integral \(O((1+k_i)^{-1/2})\); Stirling gives the same factor for the exact Poisson coefficient relative to its saddle maximum. Taking coefficients in (1) therefore gives the uniform estimate
\[
 \Pr(W_{n_i}=k_i,\ 1\le i\le r)
 =\bigl(1+O_{b,r,C}(N^{-1/2}\log^{5/2}N)\bigr)
    \prod_{i=1}^r\Pr(\operatorname{Poisson}(\lambda_{n_i})=k_i).
 \tag{3}
\]
In particular the same relative comparison to the product of the individual *true* probabilities holds. Zero counts need no saddle approximation.

For \(k_n=\lfloor x\log n\rfloor\) with \(I(x)<1\), the one-sum mass is \(n^{-I(x)+o(1)}\) uniformly in \([N,2N]\). The usual mean estimate follows by the arcsine Riemann sum (or see Weil). The number of sums in the block at their marked count has mean \(\gg N^{1-\alpha}\) for any fixed \(I(x)<\alpha<1\); by (3) its variance is at most the mean plus \(O(N^{-1/2}\log^{5/2}N)\) times the mean squared. Thus the probability of no such count is summable along dyadic \(N\). In the other direction, Chernoff at the one-sum matching and a union bound exclude counts beyond any fixed outer threshold with \(I(x)>1\), also summably. Approximate the two roots by countably many interior and exterior thresholds. This proves the block-extrema theorem, including \(x_-=0\) at \(\mu\le1\). When \(\mu<1\), apply the same second-moment argument at \(x=0\) to actual unrepresented sums: for even \(n\) imposing \(X_{n/2}=0\) changes the one-sum probability by \(1+O(\eta)\), since that vertex is unused in its own matching. The two-sum relative estimate is retained up to \(O(\eta)\), by subtracting the event \(X_{n_i/2}=1\): force that vertex to 1, delete its incident edges to majorize the zero event, and use (1) for the remaining edge sets. Their means change by \(O_r(\eta)\) at a vertex \(n_i/2\asymp N\), so the removed event has relative probability \(O_r(\eta)\). If \(\mu>1\), the zero tail is summable over all integers directly.

## The critical missing-sum clock

For the exact eventual profile, expansion of the arcsine Riemann sum gives
\[
                 \lambda_n=\mu\log n-2\mu\log2+o(1).
\]
For detail, trim \(i/n\) to \([\delta,1-\delta]\), \(\delta=(\log n)^{-6}\); the discarded discrete and integral tails are \(O(\sqrt\delta\log n)=o(1)\). On the trimmed interval write the product of square roots as the weight \((u(1-u))^{-1/2}\) times \(\log n+(\log u+\log(1-u))/2+O((\log\log n)^2/\log n)\) after the common factor \(c^2/n\). The Riemann errors are \(O(n^{-1}\operatorname{polylog}(n))\) by the derivative bounds; dividing by two gives the unordered sum and the diagonal is negligible. The full integral of either log term against the arcsine weight equals \(-2\pi\log2\), by \(u=\sin^2\theta\).

At \(\mu=1\), (3) gives probability \((4+o(1))/n\) of zero unordered representations and uniformly relative independence of any fixed bank. The diagonal correction has expectation \(o(1)\) on \([N,bN]\) since its vertex is independent of its own matching. The factorial moments of the count of missing sums in this window therefore converge to \((4\log b)^j\) for each fixed \(j\), first for unordered counts and then the distribution transfers to the actual missing-sum count. Disjoint macroscopic windows give independent Poisson counts by the same mixed factorial-moment argument. The positive limiting probability of a missing sum in a dyadic block gives positive probability of infinitely many misses. This is a tail event modulo a null set: changing bit \(X_i\) for a fixed \(i\) can change missing-sum status at \(n\) only if \(X_{n-i}=1\) and the other matching edges all fail. That event has probability \(O(p_{n-i}/n)\), summable; the diagonal at \(2i\) is a single exception. A countable intersection over finite prefixes and Kolmogorov's zero-one law give infinitely many misses almost surely. No assertion about critical zero counts is made for a general \(p_i\sim c\sqrt{\log i/i}\) with unspecified second-order error.

## Exact replay

The following finite diagnostic matches the deletion recurrence to direct Bernoulli enumeration for 891 pairs of marks and sums on twelve sites. For two different sums the alternating matching graph has no cycles: composing its two reflections gives a nonzero translation. A path recurrence is (2) with its terminal consecutive component exposed.

~~~javascript
const d=13n,N=12,ps=Array.from({length:N},(_,i)=>BigInt((i*7+3)%12+1));
function pathValue(P,t){
 const m=t.length, f=[d];
 for(let j=1;j<=m;j++){
   let v=d*f[j-1], mult=P[j];
   for(let l=1;l<=j;l++){
     mult*=P[j-l]*t[j-l];
     v+=mult*(j-l-1<0?1n:f[j-l-1]);
   }
   f[j]=v;
 }
 return f[m];
}
let checks=0;
for(let n=3;n<=13;n++)for(let m=n+1;m<=17;m++){
 const edges=[];
 for(const [s,k] of [[n,0],[m,1]])for(let i=1;i<s-i;i++)if(s-i<=N)edges.push([i-1,s-i-1,k]);
 const adj=Array.from({length:N},()=>[]);
 for(const [u,v,c] of edges){adj[u].push([v,c]);adj[v].push([u,c]);}
 for(const z0 of [0n,1n,2n])for(const z1 of [0n,2n,3n]){
  const z=[z0,z1];
  let direct=0n;
  for(let mask=0;mask<1<<N;mask++){
   let term=1n;
   for(let i=0;i<N;i++)term*=mask>>i&1?ps[i]:d-ps[i];
   for(const [u,v,c] of edges)if((mask>>u&1)&&(mask>>v&1))term*=z[c];
   direct+=term;
  }
  let recurrence=1n;const seen=new Set();
  for(let j=0;j<N;j++)if(!seen.has(j)&&adj[j].length<=1){
   let i=j,prev=-1,P=[],t=[];
   while(true){if(seen.has(i))throw Error("cycle");seen.add(i);P.push(ps[i]);
     const e=adj[i].find(x=>x[0]!==prev);if(!e)break;
     t.push(z[e[1]]-1n);prev=i;i=e[0];
   }
   recurrence*=pathValue(P,t);
  }
  if(recurrence!==direct||seen.size!==N)throw Error("polymer");
  checks++;
 }
}
if(checks!==891)throw Error(String(checks));
console.log(checks);
~~~
