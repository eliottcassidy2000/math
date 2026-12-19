# Branching makes robust cycle protection arbitrarily dearer than unique minima

2026-12-19. Extend the [ladder comparison](https://github.com/eliottcassidy2000/math/blob/60e87f64a2c41948f875c5ccd07ecf8e498730a8/research/ladder-masked-robust-unique-minimum-versus-cycle-amplitude.md) to the Cartesian product of a finite tree with a two-vertex rung. Signed edge floors are integers of absolute value at most $M$, and every edge may independently change by an integer in $[-B,B]$.

**Unique cheapest named matchings.** For every tree with at least one edge the exact amplitude is $B+1$. Give both copies of each tree edge weight $B+1$ and every rung weight $-B-1$. A simple cycle is the perimeter along a tree path: every crossed tree edge separates the tree into two parts, so the cycle has to use both copies; a branching vertex of the projected support would force some original vertex to have degree more than two on the cycle. Rungs thus occur only at the two ends. If two minimum matchings of an induced named square minor differ, a cycle in their symmetric difference has an endpoint whose rung is absent from one of the matchings. That matching uses both copies of the first tree edge, and replacing these two edges by the two adjoining rungs strictly improves it after every permitted edit. The necessary edges are present because the minor is induced by its named vertices. Conversely, for $M\le B$ the adversary can flatten one named square, creating a tie.

**All cycles on a star prism.** For a star with $k$ leaves, put $A=4B+1$ and $D=6B+1$. For $k=1$ the least amplitude is $B+1$. For $k\ge2$ it is exactly
$$
\max\left(
 \left\lceil\frac{A+(\lceil k/2\rceil-1)D}{4}\right\rceil,\ 
 \left\lceil\frac{2A+(k-2)D}{6}\right\rceil
\right).
$$
It grows linearly in the number of branches even though the unique-minimum budget is constant.

**Exact packing proof.** Orient each square's alternating sum $c_i$ so the central rung has the same sign in every square. Single-spoke cycles have sum $c_i$ and two-spoke cycles have sum $c_i-c_j$ up to sign. These are all cycles by the tree-path description. A cycle of length $\ell$ is secure against independent edits exactly when its alternating sum has absolute value at least $\ell B+1$, because every integer adjustment through $\ell B$ in either direction is achievable. Thus pack $k$ integers with $|c_i|\ge A$ and $|c_i-c_j|\ge D$. They must lie in one common interval $[r-3M,r+3M]$ for $|r|\le M$, and any such packed values can be realized: the three other signed edges of each square are independent across leaves and can sum to any integer in $[-3M,3M]$.

If there are $u$ negatives and $v$ positives, the closest extremes to zero are $-A-(u-1)D$ and $A+(v-1)D$. The canonical packing starting at these inner thresholds meets the cross-zero separation because $2A\ge D$. It fits some allowed interval exactly when the extreme magnitudes are at most $4M$ and their span at most $6M$; these inequalities say the constraints on $r$ intersect. Minimizing the larger magnitude balances $u,v$, giving the formula. An all-one-sign packing costs $\lceil(A+(k-1)D)/4\rceil$, no less than the balanced cost: both terms in the balanced maximum are bounded by this one-sign cost since $A\le D$. This proves sharpness and provides integral floors. A common shift makes all floors nonnegative without affecting any comparison.

The replay checks the explicit formula against greedy one-dimensional packing for 180 pairs $(B,k)$. This is an ordinary graph matching and local floor statement, not arithmetic descent.

```js
let N=0;
for(let B=0;B<=5;B++)for(let k=1;k<=30;k++){
 const A=4*B+1,D=6*B+1;
 const M=k===1?Math.ceil(A/4):Math.max(Math.ceil((A+(Math.ceil(k/2)-1)*D)/4),Math.ceil((2*A+(k-2)*D)/6));
 const possible=M=>{
  for(let r=-M;r<=M;r++){
   let u=r-3*M, n=0;
   while(u<=r+3*M){if(Math.abs(u)<A)u=A;if(u<=r+3*M){n++;u+=D;}}
   if(n>=k)return true;
  }return false;
 };
 if(!possible(M)||possible(M-1))throw Error([B,k,M]);N++;
}
if(N!==180)throw Error(N);
```
