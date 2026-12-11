# Adaptive arrow queries still need a linear budget to detect circulation

[One star is optimal for a predetermined linear budget](gaussian_circulation_sparse_star_optimality_majorization_20261211.md). Adaptivity cannot improve the **order** of that budget: if any algorithm observes $m=o(n)$ edges, its transcript under Gaussian circulation has vanishing total variation from its transcript under independent arrows. This holds even if it sees the actual Gaussian values, not just signs, and even if it chooses its next edge using every value already observed.

More quantitatively, normalize each individual current to variance one, and let $P_0,P_1$ be the full adaptive transcript laws under independent Gaussian currents and Gaussian circulation. For any $m\le bn$ with fixed $b<1$,
$$
 D_{\mathrm{KL}}(P_0\Vert P_1)=O_b(m^2/n^2),\qquad
 d_{\mathrm{TV}}(P_0,P_1)=O_b(m/n).
$$
For $m=o(n)$ the right side of the KL bound is at most $(1+o(1))m(m-1)/n^2$, uniformly over strategies. The $O(n)$ threshold for nonvanishing advantage is sharp even for sign-only queries, by taking a predetermined star of positive linear size. Optimal adaptivity at a fixed positive fraction of $n$ is left open.

## The conditional mean is a filtered current divergence

Use a fixed orientation reference for each possible edge. At step $t$, let $B_t$ be the $n$-by-$t$ incidence matrix of the distinct edges seen so far, $Y_t$ their actual observed values, $L_t=B_tB_t^{\mathsf T}$, and $D_t=B_tY_t$. Condition also on the algorithm's random seed, identical under the two laws. Repeated reads give no new information and can be omitted, and a stopping rule can be padded with unused queries. Once the history values are fixed, the chosen edge labels impose no extra condition: they are functions of those same values and seed. Thus the usual Gaussian conditional formula applies to that selected set.

For the next edge with incidence column $b_e$, its conditional variance $v_e$ and mean $\mu_e$ under circulation obey
$$
 \Sigma_t=(nI-B_t^{\mathsf T}B_t)/(n-2),\qquad
 h_e=-B_t^{\mathsf T}b_e/(n-2),\qquad
 v_e=1-h_e^{\mathsf T}\Sigma_t^{-1}h_e,
$$
$$
 \mu_e=h_e^{\mathsf T}\Sigma_t^{-1}Y_t
       =-b_e^{\mathsf T}(nI-L_t)^{-1}D_t .
$$
The last equality moves the inverse across the incidence matrix. No independence assumption is made about the selected labels.

The operator norm of $L_t$ is at most $t+1$: the absolute row sum of $B_t^{\mathsf T}B_t$ for edge $ij$ is $d_i+d_j$, and at most $t$ edges touch one or both endpoints. The same bound with $t+1$ edges keeps the joint covariance bounded below by a constant depending only on $b$. In particular $v_e$ is bounded below, either by the Schur-complement characterization or from the bottom diagonal entry of the precision matrix. Each entry of $h_e$ has magnitude at most $1/(n-2)$, so $1-v_e=O_b(t/n^2)$ uniformly over histories and the next queried edge.

## Adaptivity does not increase the expected divergence energy

Under the null, the next raw current $Y$ is standard normal and independent of the past; $b_e$ is chosen before seeing it. The divergence updates by $D_{t+1}=D_t+b_eY$, so its expected squared norm increases by exactly two conditional on the past. Thus $\mathbb E_0\|D_t\|^2=2t$, even for a strategy specifically designed to chase large past imbalances. Since $\|b_e\|^2=2$, the single-edge mean obeys the strategy-uniform bound
$$
             \mathbb E_0\mu_e^2\le \frac{4t}{(n-t-1)^2}.
$$

Use the relative-entropy chain rule in the direction **null versus circulation**, so the average uses that exact martingale energy. The edge choices themselves contribute no entropy conditional on the history. A single fresh response contributes
$$
 D_{\mathrm{KL}}(N(0,1)\Vert N(\mu_e,v_e))
   =\frac12\bigl[\log v_e+(1+\mu_e^2)/v_e-1\bigr]
   \ll_b \mu_e^2+(1-v_e)^2 .
$$
Summing gives the first bound; if $m=o(n)$, then $v_e=1+o(1)$ uniformly and the leading inequality is $\frac12\sum_t4t/n^2=(1+o(1))m(m-1)/n^2$, with the variance term smaller. Pinsker gives the TV statement. Dropping the Gaussian magnitudes or reporting only the final decision cannot increase TV, and any sign-only adaptive strategy is a raw-current strategy that just ignores magnitudes.

The finite replay uses a nontrivial adaptive selector and checks the exact energy recurrence on all 1,023 internal histories with independent two-point innovations. This identity uses just their conditional mean zero and variance one, so the same recurrence applies to the Gaussian null.

```js
const n=8,m=10,tot=Array(m+1).fill(0),cnt=Array(m+1).fill(0);
const E=Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
let checks=0;
function dfs(d,seen,t) {
  tot[t]+=d.reduce((s,x)=>s+x*x,0);cnt[t]++;
  if(t===m)return;
  let best=-1,k=-1;
  for(let j=0;j<E.length;j++)if(!seen.has(j)){
    const [i,h]=E[j],v=Math.abs(d[i]-d[h]);
    if(v>best){best=v;k=j}
  }
  const [i,h]=E[k];seen.add(k);
  const base=d.reduce((s,x)=>s+x*x,0);let children=0;
  for(const e of [-1,1]){
    d[i]+=e;d[h]-=e;children+=d.reduce((s,x)=>s+x*x,0);
    dfs(d,seen,t+1);d[i]-=e;d[h]+=e;
  }
  if(children!==2*base+4)throw Error("energy");
  seen.delete(k);checks++;
}
dfs(Array(n).fill(0),new Set(),0);
if(tot.some((x,i)=>x!==2*i*cnt[i]))throw Error("martingale");
console.log({checks,means:tot.map((x,i)=>x/cnt[i])});
```
