# Exact 2–4-fiber ceiling at orders 62–66 on the 27-line host

The [same-order comparison through 61](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) left order 62 open: its cap-two witness has 648 edges while unrestricted cap one is at most 657. The cap-two witness cannot be improved by changing the local masks or the fiber sizes within {2,3,4} on that host. The same proof gives exact template optima through order 66, without enumerating any fiber assignments.

| Order | 62 | 63 | 64 | 65 | 66 |
|---|---:|---:|---:|---:|---:|
| Optimal cap-two lift with sizes 2,3,4 | 648 | 664 | 682 | 700 | 720 |
| Upper bound if at least one size-4 fiber is used | 644 | 660 | 676 | 694 | 712 |

In fact every optimum in this window uses only sizes 2 and 3. These are local-template results, not unrestricted bounds or a solution to [Erdős #600](https://www.erdosproblems.com/600).

## Two nested edge counts

Let G be the 27-line intersection graph with parameters (27,10,1,5); its 135 edges lie in 45 unique page triangles. Give each vertex a fiber of size 2, 3 or 4. Put S={size ≥3}, R={size 4}, and write \(m=|S|+|R|=n-54\). All new triangles project to old pages, so the cap-two edge score is the sum of the local scores on the old pages. The exact small-mask table is:
\[
\begin{array}{c|rrrrrrrrrr}
\text{sizes}&222&223&224&233&234&244&333&334&344&444\\
\text{max edges}&12&14&16&18&20&24&21&25&30&36
\end{array}
\]
See the rectangle enumerator in the [unequal lift](https://github.com/eliottcassidy2000/math/blob/a1ce39b2230d089c33d0362d560f27487200c716/research/erdos600_unequal_page_lift_969_edges_at_order_81_20261214.md), the [exact 81-order spectral reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/c14b3790cc4c3aa687e55ec82cc9ddf1aad98ce1/abstract-concepts/schlafli-81-unequal-fiber-exact-969.md), and the [444 proof](https://github.com/eliottcassidy2000/math/blob/161f8a6df4d64b0af6d54f55d6852f0ba54e1f67/research/erdos600_sharp_equal_fiber_crown_lift_20261214.md). On each page, upper bound the score by 12 plus twice the number of S-marks and R-marks and twice each induced S-edge and R-edge. The bound is exact except for 333 (excess 3) and 334 (excess 1). Summing, using five pages at every old vertex and one at every old edge, gives
\[
 E_{\mathrm{lift}}\le 540+10m+2e_G(S)+2e_G(R).
\]
If R is empty the exact score is \(540+10m+2e_G(S)-3T_G(S)\).

The adjacency identity \(A^2=5I-4A+5J\) shows that all eigenvalues perpendicular to constants are 1 or −5. Hence for a k-subset U,
\[
 e_G(U)\le (k+k^2/3)/2.
\]
This follows by projecting its indicator to the constant vector and bounding the remaining Rayleigh quotient by 1. With \(R\ne\varnothing\), \(|S|\ge|R|\) and their sum is m, convexity gives
\[
 e_G(S)+e_G(R)\le \left\lfloor m/2 + ((m-1)^2+1)/6 \right\rfloor.
\]
Substitution yields the last row of the table. The reduction is useful here because even the coarsest bound after dropping the page penalties is strictly separating for every nonempty R.

## No size-4 fibers: the only rounding issue is at m=9

For \(m=8,10,11,12\) the eigenvalue bound gives respectively 14,21,25,30 induced edges, and examples attain each while avoiding all old triangles. At \(m=9\) the spectral upper bound is 18. Equality forces the centered indicator to be a 1-eigenvector, so \(A1_S=1_S+3\mathbf1\); thus G[S] is 4-regular. A triangle-free 4-regular graph on nine vertices is impossible. If bipartite, its parts have equal size; if not, a shortest odd cycle is chordless and of length 5, 7 or 9. Its cross edges to the remaining vertices number twice its length, but every outside vertex can meet at most \(\lfloor\ell/2\rfloor\) vertices of a chordless length-\(\ell\) cycle in a triangle-free graph. This yields at most 8, 6 or 0, respectively, all too few. Therefore if there are 18 edges the triangle penalty costs at least three, giving \(2e_G(S)-3T_G(S)\le33\); if there are at most 17 the score is at most 34, attained by a triangle-free 17-edge subset. The replay lists one set for each m and checks every edge in the actual lift.

The exact result isolates what to change at order 62. A better lower bound must either leave the {2,3,4} fiber bank, use a different base, or add triangles that do not project to a single original page. It does not exclude a repair that alters support across pages, or a stronger cap-one upper bound.

```js

function witness(S){
 const P=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)P.push([i,j]);
 function old(u,v){if(u>v)[u,v]=[v,u];if(v<12)return u<6&&v>=6&&u!==v-6;if(u<12)return P[v-12].includes(u%6);return P[u-12].every(i=>!P[v-12].includes(i));}
 const idx=[],n=54+S.length;let r=0;for(let i=0;i<27;i++)idx[i]=Array.from({length:S.includes(i)?3:2},()=>r++);
 const A=Array.from({length:n},()=>new Uint8Array(n));let triangles=0,e=0;
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(old(i,j))for(let k=j+1;k<27;k++)if(old(i,k)&&old(j,k)){
  triangles++; const Q=[i,j,k].sort((x,y)=>idx[y].length-idx[x].length);
  const s=Q.filter(v=>idx[v].length===3).length;
  for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)idx[Q[a]].forEach((u,x)=>idx[Q[b]].forEach((v,y)=>{
   if(x===y&&a===0&&(b===1&&s>=1||b===2&&s===3))return;
   if(A[u][v])throw Error("two base pages");
   A[u][v]=A[v][u]=1;e++;
  }));
 }
 if(triangles!==45)throw Error("base count");
 const h=[0,0,0];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(A[u][v]){
  let d=0;for(let w=0;w<n;w++)d+=A[u][w]&A[v][w];
  if(d!==1&&d!==2)throw Error("bad cap");
  h[d]++;
 }
 return [n,e,h.slice(1)];
}

const marks=[
 [0,1,2,3,6,7,10,11],
 [1,2,4,6,9,14,17,22,25],
 [1,2,6,9,11,14,16,17,19,25],
 [0,1,2,3,4,6,7,8,9,10,11],
 [...Array(12).keys()]
];
const checks=marks.map(witness);
if (JSON.stringify(checks.map(([n,e])=>[n,e]))!==JSON.stringify([[62,648],[63,664],[64,682],[65,700],[66,720]])) throw Error("lift totals");
console.log(checks);

```
