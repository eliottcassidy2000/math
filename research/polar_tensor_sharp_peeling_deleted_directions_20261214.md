# The deleted-direction polar tensors peel at exactly their ternary dimension

Let G_r be the 81-vertex Brouwer–Haemers affine polar graph with r parallel isotropic triangle directions deleted, 0≤r≤3. The choices of directions may differ between factors. For a tensor of k such graphs let R be the sum of their deletion counts. Then the exact fewest initial vertices needed to peel every triangle value is

    5k+1      if R=0,
    5k+R      if R>0.

This is a local reconstruction theorem, not the unrestricted Erdős #600 extremal comparison. A single missing direction uses up the original one-point offset in the seed formula and does not initially raise the total seed count. Every further deletion increases the sharp seed requirement by one.

## Lower bound

Use the [integral deleted-direction Smith calculation](https://github.com/eliottcassidy2000/math/blob/8e88dc177121f692ed89dba8dcadf44a3318842c/research/ramanujan_polar_tensor_smith_deleted_direction_switch.md). Modulo 3, the full tensor has kernel dimension 5k+1; with any deletion, the 2R zero Smith columns and 5k−R valuation-one columns give dimension 5k+R. Any peeling seed set must determine arbitrary F3 kernel words: a triangle relation uniquely gives a third value from its two known values. Its size is therefore at least the corresponding dimension, even if the reconstruction algorithm was originally posed over F2.

## Nested representatives and marked bridges

Use the quadratic form x0^2+x1^2+x2^2−x3^2. Take the first r of the directions (1,0,0,1),(0,1,0,1),(0,0,1,1) as the deleted representatives. Any set of at most three distinct isotropic directions can be sent to these by the isometry/similitude argument in the Smith calculation, after replacing x2^2−x3^2 by its hyperbolic product coordinates. This can be done independently in each factor, and tensor factors can be reordered. Choose one with the **largest** deletion count r as the distinguished first factor throughout.

The table and evaluator below certify seed bases of size 6 for r=0 and 5+r for r>0. They also certify the following for every r≥s: in B=G_r×G_s, all diagonal sites plus a list of 5+s off-diagonal bridge sites peel the whole graph. Moreover every listed bridge has a common-neighbor diagonal site, with a retained edge to it in each respective factor. The full pair (0,0) and full base use the [earlier additive welding certificate](https://github.com/eliottcassidy2000/math/blob/43cfa5825d3276951cba4d2b8fea788f3a8b857a/research/weil_polar_tensor_exact_peeling_seed_number_additive_welding_20261214.md); the nine other bridge lists are new.

To append G_s, duplicate the distinguished coordinate of every old seed. Since G_r⊆G_s in the nested representatives, all old peeling steps copy to the diagonal. Thus the tensor of the remaining factors gives a full fiber over every diagonal label in B. Add a single arbitrary site over each off-diagonal bridge. A bridge b has a diagonal neighbor d and paired third vertex b' in B. The full d-fiber permits alternating transport between b and b' along any chosen walk of the remaining tensor: use the third vertex of each walked edge in the full d-fiber as the other known point. The remaining tensor is connected and permits walks of either parity between any fixed endpoints. Indeed each factor is connected (its ≥7 retained directions span F3^4, since a hyperplane contains at most four isotropic directions), has an odd triangle, and permits padding by backtracks so all sufficiently long lengths of either parity work. These lengths synchronize across factors. Hence the one bridge seed fills the b- and b'-fibers. If there are no remaining factors, the bridge lists apply directly. The certified two-factor peeling now lifts to full fibers, as every remaining-tensor site lies on some triangle. This adds 5+s sites for a new factor of type s. Starting with the largest deletion count gives exactly the stated formula.

## Deterministic finite replay

```js
const n=81,V=Array.from({length:n},(_,j)=>[1,3,9,27].map(p=>Math.floor(j/p)%3));
const mod=x=>((x%3)+3)%3;
function dr(a,b){const d=V[b].map((v,i)=>mod(v-V[a][i])),f=d.find(x=>x);return d.map(x=>mod(x*f)).join('')}
function graph(r){const omit=['1001','0101','0011'].slice(0,r),T=Array.from({length:n},()=>new Int16Array(n).fill(-1)),adj=V.map(()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let q=V[i].reduce((s,x,k)=>s+(k===3?-1:1)*(x-V[j][k])**2,0);if(q%3||omit.includes(dr(i,j)))continue;
let z=V[i].reduce((z,x,k)=>z+((6-x-V[j][k])%3)*3**k,0);T[i][j]=T[j][i]=z;adj[i].push(j);adj[j].push(i);}return {T,adj};}
const G=Array.from({length:4},(_,i)=>graph(i));
function peel(seed,A,B=null){const N=B?n*n:n,seen=new Uint8Array(N),q=[];function put(i){if(!seen[i]){seen[i]=1;q.push(i);}}for(const i of seed)put(i);for(let t=0;t<q.length&&q.length<N;t++){let u=q[t];if(!B){for(const a of A.adj[u])if(seen[a])put(A.T[u][a]);continue;}let x=(u/n)|0,y=u%n;for(const a of A.adj[x])for(const b of B.adj[y])if(seen[a*n+b])put(A.T[x][a]*n+B.T[y][b]);}return q.length;}
const base=[[0,58,24,39,29,9],[0,52,70,3,56,38],[0,33,50,15,54,35,1],[0,67,35,44,10,11,76,80]];
const bridge={"1,0":[[0,12],[13,45],[67,40],[19,55],[3,39]],"1,1":[[24,8],[16,80],[23,79],[13,14],[73,25],[56,73]],"2,0":[[67,27],[79,13],[30,6],[12,65],[51,19]],"2,1":[[17,61],[47,36],[8,20],[42,24],[46,3],[22,49]],"2,2":[[52,46],[41,12],[28,74],[31,12],[36,21],[64,54],[28,57]],"3,0":[[61,55],[66,22],[40,23],[3,41],[21,2]],"3,1":[[56,62],[63,70],[17,45],[38,7],[59,41],[69,71]],"3,2":[[43,56],[69,61],[1,8],[36,1],[2,23],[35,44],[15,44]],"3,3":[[59,77],[9,62],[13,28],[21,20],[48,37],[80,15],[11,49],[1,49]],"0,0":[[47,3],[34,67],[15,74],[76,41],[36,8]]};
for(let r=0;r<=3;r++){
 if(base[r].length!==(r===0?6:5+r)||peel(base[r],G[r])!==n)throw Error('base '+r);
 for(let s=0;s<=r;s++){
  const A=G[r],B=G[s],bs=bridge[r+','+s];
  if(bs.length!==5+s)throw Error('length');
  for(const [x,y] of bs)if(x===y||!A.adj[x].some(z=>B.T[y][z]>=0))throw Error('unweldable bridge');
  if(peel([...V.map((_,i)=>i*(n+1)),...bs.map(([i,j])=>i*n+j)],A,B)!==n*n)throw Error('pair');
 }
}
```

Starting from the full diagonal in the finite replay is a check of the interface, not an assumption that initial seeds on the off-diagonal can buy entire fibers. The alternating walk is what lets the marked points and the prefilled diagonal generate those fibers.
