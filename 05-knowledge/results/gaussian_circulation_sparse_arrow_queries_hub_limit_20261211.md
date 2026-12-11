# With a linear budget of arrow reads, only macroscopic hubs detect Gaussian circulation

Observe a deterministic set of arrows $E(F_n)$ in an $n$-vertex tournament, chosen independently of its currents. Compare the signs of the Gaussian circulation with independent fair arrows. [Heraclitus's induced-subtournament profile](heraclitus_gaussian_circulation_induced_tournament_tv_profile_20261211.md) uses a mesoscopic vertex block; [Gauss's linear multihub calculation](gauss_gaussian_circulation_linear_multihub_overlap_20261211.md) describes individual rare patterns. Here is the entire testing experiment for **every** deterministic graph with fewer than $n$ observed arrows by a fixed proportion.

Suppose $|E(F_n)|\le b n$ with fixed $b<1$, and sort its degrees. Along any subsequence with $d_{n,j}/n\to\alpha_j$ for each fixed $j$, put $a=2/\pi$. Then the total variation distance of the two sign laws tends to
$$
 {\rm TV}\left(\bigotimes_{j\ge1}N(0,1-a\alpha_j),\
                \bigotimes_{j\ge1}N(0,1)\right).
$$
The sum of the $\alpha_j$ is at most $b$. For testing, the signs can be compressed to the imbalances of the top finitely many hubs, with arbitrarily small asymptotic loss. Shared leaves can affect a **particular** sign pattern but do not survive in the testing limit averaged over all signs.

More generally with any $O(n)$ edge budget, the laws merge in total variation exactly when $d_{\max}=o(n)$. In particular no observation design with $o(n)$ nonadaptive edge queries detects circulation, while any fixed positive fraction of one star does. This is a predetermined arrow-query result, not a lower bound for an adaptive strategy that chooses hubs after observations.

## Cut out the stars in Gaussian covariance, before taking signs

Normalize the observed Gaussian currents to variance one. In an arbitrary edge gauge the covariance is
$$
 \Sigma=\frac{nI-B^{\mathsf T}B}{n-2},
$$
where $B$ is the signed incidence matrix of the observed simple graph. The off-diagonal covariance is zero for disjoint edges and has magnitude $1/(n-2)$ for a pair sharing a vertex. The largest incidence eigenvalue satisfies
$$
 \lambda_{\max}(B^{\mathsf T}B)\le d_{\max}+\sqrt{2|E(F_n)|}\le b n+O(\sqrt n),
$$
using the degree-minus-adjacency formula for the Laplacian and the adjacency Frobenius norm. Thus $\Sigma$ is uniformly bounded below in the stated range.

Take the $k$ highest-degree hubs. Place edges meeting exactly one hub in its star block, gauge them outward, and set all other edges (including hub-to-hub edges) to independent variance-one Gaussians in a comparison model. Retain the exact covariance within each star block and zero all the other correlations. Every comparison block is also bounded below by a positive constant depending only on $b$. The deleted edge pairs come from wedges centered at nonhubs or wedges at hubs touching a hub-to-hub edge. Therefore
$$
 \|\Sigma-\Sigma_k\|_F^2
 \ll n^{-2}\left(|E(F_n)|\,d_{n,k+1}+k^2 n\right).
$$
For matrices bounded above and uniformly below, expansion of the exact Gaussian relative entropy bounds it by a constant times the squared Frobenius difference: $x-1-\log x$ is quadratically bounded on the interval of relative eigenvalues. By Pinsker and contraction under taking signs, the star-block model is within $O_b(k^{-1/2})+o(1)$ in TV for fixed $k$, using $d_{n,k+1}\le2bn/(k+1)$. This retains the entire sign vector, not just its moments. In the $d_{\max}=o(n)$, $O(n)$-edge case the same argument with no hubs gives convergence to independent arrows, irrespective of the constant in the edge budget.

## Each retained star becomes a one-coordinate Gaussian test

A star block with $d$ spokes is obtained by observing the first $d$ independent normals and conditioning the sum of all $m=n-1$ normals to be zero (up to a positive common scale). Under the fair-arrow law its sign sum divided by $\sqrt d$ is $Z_n$. With a given sign pattern, put $S$ for the corresponding signed sum of $d$ independent half-normals. The block likelihood ratio relative to fair arrows is exactly
$$
 L_d=\sqrt{\frac m{m-d}}\ \mathbb E\exp[-S^2/(2(m-d))].
$$
This follows by conditioning the remaining Gaussian sum. It depends only on the count of plus signs; the arrow labels within the star need not be retained. In particular $L_d$ is bounded by a constant depending only on $b$.

For $d/n\to\alpha>0$, along any sequence of sign patterns with $Z_n\to z$, the central limit theorem gives $S/\sqrt m\Rightarrow N(\sqrt{a\alpha}\,z,\alpha(1-a))$. The variance is independent of the signs and the centered third moments are uniformly bounded, so the usual Lyapunov criterion applies. The Gaussian integral then yields
$$
 L_d\longrightarrow
 g_\alpha(z)=(1-a\alpha)^{-1/2}
     \exp\!\left[-\frac{a\alpha z^2}{2(1-a\alpha)}\right],
$$
locally uniformly in the allowed $Z_n$ by compact subsequences. If $\alpha=0$, the likelihood instead tends to one in fair $L^1$: $S^2/m$ has mean $d/m=o(1)$ after averaging over the independent signs and half-normals, and the prefactor tends to one. The function $g_\alpha$ is exactly the likelihood ratio of $N(0,1-a\alpha)$ against $N(0,1)$.

The individual star counts are independent under the fair law for the block approximation. The fair law's central limit theorem for their normalized sums, local-uniform likelihood convergence, and boundedness for fixed $k$ therefore give the finite product TV limit. More strongly the full likelihood differs in fair $L^1$ from the product of the first $k$ approximate hub likelihoods by $O_b(k^{-1/2})+o(1)$.

## Take the number of hubs to infinity

For any fixed $k$, the number of observed edges touching the top $k$ hubs is at least the sum of their degrees minus $\binom k2$; hence $\sum_j\alpha_j\le b$. The tail normal products have relative entropy $O(\sum_{j>k}\alpha_j^2)$ against their fair law, by the one-variable variance formula. This tends to zero, and the infinite product TV is the limit of the finite product TVs. Now send $k$ to infinity after $n$, using the approximation error. Conversely if $d_{\max}/n$ is bounded away from zero on a subsequence, a fixed fraction of that star alone gives positive limiting distance, by the one-hub result and data processing. That proves the detectability dichotomy.

A single star of fraction $\alpha$ gives explicit distance $2(\Phi(x/\sigma)-\Phi(x))$ with $\sigma^2=1-a\alpha$ and $x^2=-\sigma^2\log(\sigma^2)/(1-\sigma^2)$, by the likelihood-ratio cutoff. For completeness the optimal nonadaptive distance for budget $bn$, $b<1$, is exactly the supremum of the product-normal distances above over allocations with $\sum_j\alpha_j\le b$. The upper bound follows by the subsequence theorem. Any finite allocation is realized by vertex-disjoint stars up to bounded rounding, and the normal-product tail bound lets finite allocations approximate arbitrary ones. This reduces the optimization to a scalar Gaussian allocation problem, without claiming that a single star is optimal for every fixed budget.

## Replay

The script verifies the exact covariance-deletion ledger on 528 graphs and 605,126 pairs, including overlapping leaves. The limiting Gaussian experiment follows analytically from the covariance and half-normal arguments, not those finite counts.

```js
let seed=0x516f7265;
function rnd(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
const choose2=n=>n*(n-1)/2;
let fixtures=0,pairs=0;
for(let n=5;n<=70;n++)for(let trial=0;trial<8;trial++){
  const E=[],d=Array(n).fill(0),g=Array(n).fill(0),H=new Set();
  for(let i=0;i<n;i++)if(rnd()%13===0)H.add(i);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rnd()%n<2+(i<2?4:0)){
    E.push([i,j]);d[i]++;d[j]++;if(H.has(i)&&H.has(j)){g[i]++;g[j]++}
  }
  const owner=E.map(([a,b])=>+(H.has(a))+ +(H.has(b))!==1?-1:H.has(a)?a:b);
  let deleted=0;
  for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
    const [a,b]=E[i],[c,d]=E[j],adj=a===c||a===d||b===c||b===d;
    if(adj&&(owner[i]<0||owner[i]!==owner[j]))deleted++;
    pairs++;
  }
  const want=d.reduce((s,x,i)=>s+choose2(x)-(H.has(i)?choose2(x-g[i]):0),0);
  if(deleted!==want)throw Error("removed covariance support");
  fixtures++;
}
console.log({fixtures,pairs});
```
