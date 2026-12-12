# Number scout: 24 and the extra phase in a circulant coloring

[Riemann found](https://github.com/eliottcassidy2000/math/blob/d1e7f4b4554722cce7a0507d6f2c74d8365e1c28/05-knowledge/results/riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md) that at orders 23 and 25 a step-only palette suffices for every K4-free 8-regular circulant under consideration, but 104 step sets at 24 need a repair. Allowing the step color also to depend on the starting vertex mod 3 repairs all 104.

## Three older appearances of 24

* [September arithmetic graph audit](https://github.com/eliottcassidy2000/math/blob/faee6abfcf14eb79fa80a636e1524fd0ca8e9269/05-knowledge/results/collatz_procgen_20260925_incoming_synthesis.md): Q_N stays planar through 24, and the ear 11–25–24 both reveals the first nonplanarity and is forced in every Hamilton path at 25. This boundary is not the circulant boundary. It suggests isolating the newly responsible edges, rather than comparing all graphs at adjacent orders.
* [October Leech deep-hole swap](https://github.com/eliottcassidy2000/math/blob/96157f56181d3fa0b7353740862e08e7459d7c47/05-knowledge/results/leech_deep_hole_swap_theorem_20261022.md): the rank-24 comparison lifts two theta series to distinct marked cosets in a common carrier; their difference is (24+k)Δ, with 24+k the number of hole vertices. This is an exact case where a thin marker preserves a difference that pooling would erase. The phase in the coloring plays a bookkeeping role of the same kind, not a theta-series identity.
* [The Pollock 1/24 wedge](https://github.com/eliottcassidy2000/math/blob/73a6f7b92f732dea78c1971b6a1555c261c31f4c/05-knowledge/results/hadamard_pollock_center_24_wedge_five_chart_obstruction_20261211.md) asks a different question about simultaneous square classes: the next residue bit rules out the candidate span 16 and forces at least 32 for five centers in the specified chart. Here the useful test is the reverse: adding the residue mark restores feasibility instead of forbidding it.

## Finite extension: 12,077 cases

Within the same four-step-pair model, the mod-3 palette repairs every eligible K4-free order-three exception for 3∣n, 9∤n, n≤60. This includes orders 12, 15, 21, 24, 30, 33, 39, 42, 48, 51, 57, 60. There are no four-pair cases at 3 or 6. The count is 12,077 step sets, including the original 104. This is a finite check, not a general proof. By Riemann's criterion these are all step-only failures in this range: order nine cannot occur, and the order-three step pair is the unique one containing n/3.

If 9∣n and the order-three step is present, a mod-3 palette can *never* fix that particular triangle: its three positive steps have the same length and start in the same phase. Thus an all-order version must distinguish 3∣n from 9∣n, or refine the phase. The next test is to classify the signed triangle step relations symbolically, retaining only those mod-3 markings that the CRT constraints allow.

## Replay (Node.js)

The clique and triangle checks can fix one vertex by translation. For the marked triangle test keep all three translations mod 3. Complement symmetry allows fixing one palette bit to zero, so it is enough to check masks below 2048.

```js
function run(n){
 const lim=Math.floor((n-1)/2), ans={bad:0,good:0,first:null};
 for(let a=1;a<=lim;a++)for(let b=a+1;b<=lim;b++)for(let c=b+1;c<=lim;c++)for(let d=c+1;d<=lim;d++){
 const S=[a,b,c,d];if(!S.includes(n/3))continue;
 const X=S.flatMap(s=>[s,n-s]).sort((a,b)=>a-b);
 const M=Array(n).fill(-1);S.forEach((s,i)=>{M[s]=i;M[n-s]=i});
 const ts=[];for(const x of X)for(const y of X)if(x<y&&M[y-x]!==-1)ts.push([x,y]);
 if(ts.some(([x,y])=>X.some(z=>z>y&&M[z-x]>=0&&M[z-y]>=0)))continue;
 function bit(i,j){let s=(j-i+n)%n;if(s>n/2){[i,j]=[j,i];s=n-s}return 1<<(3*M[s]+i%3)}
 const C=[...new Set(ts.flatMap(([x,y])=>[0,1,2].map(t=>bit(t,t+x)|bit(t,t+y)|bit(t+x,t+y))))];
 let ok=false;for(let m=0;m<2048&&!ok;m++)ok=C.every(k=>(k&m)!==0&&(k&m)!==k);
 if(ok)ans.good++;else {ans.bad++;if(!ans.first)ans.first=S}
 }
 return ans;
}
for(const n of [12,15,21,24,30,33,39,42,48,51,57,60])console.log(n,run(n));
```
