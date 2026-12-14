# Exact fixed-mark price of one wrong binary entry

After the full uniform registered spectra are given without error, use distinct labeled binary entry probes to recover the board when at most one answer is wrong at an unknown position. The sharp budget is
```
n=1: 0
n=2: impossible with distinct entries
n=3: 8
n=5: 13
all other n≥4: ceil((12n−1)/5).
```
The same budget applies to two erasures at known positions. This follows from the [balanced-cut Hamming criterion](https://github.com/eliottcassidy2000/math/commit/90fb5d9a8c819bd47c4fd0d43f9c55b07ab48cc2), extended here from distance two to distance three; it does not correct errors in the spectral bank itself.

## Lower bound

A bank is a bipartite graph with n vertices per side. We need every proper nonempty balanced cut and every same-side pair degree sum to be at least three. An isolated vertex implies all opposite degrees at least three, hence ≥3n edges. Otherwise call vertices of degree 1 or 2 low and all others high. No edge can join two low vertices: its endpoints form a balanced pair with boundary at most two. At most one leaf is allowed, since two leaves on the same side violate the degree sum and opposite leaves violate the balanced cut. A leaf's neighbor must have degree at least four by the same balanced-pair test.

If m is the number of edges, h the number of high vertices and l∈{0,1} the leaf count, the low incidences give m≥4n−2h−l. Counting degrees on both sides gives 2m≥4n+h, since the high surplus above degree three pays for the missing low degree of the leaf. Eliminate h to get 5m≥12n−l≥12n−1. At n=2 a pair of atlas-indistinguishable boards can differ in just two of the four entries, so even all distinct marks cannot reach distance three.

## Construction for n≥8

Write n=5a+j, 0≤j≤4. Start a left component whose high vertices are rows, and a right component whose high vertices are columns. Each component comes from a high-vertex multigraph by subdividing each of its edges once into a fresh low vertex of the opposite color. Parallel high edges are allowed: their subdivisions are distinct, so the final mark graph is simple.

Let G_h be the cycle on even h high vertices plus the antipodal matching; at h=2 this is the multigraph of three parallel edges. It is 3-edge-connected: a cut of size two in the cycle isolates a proper cyclic interval, which cannot be closed under the antipodal matching. “Promote” means subdivide one high edge before subdividing all edges into low vertices, so the promoted vertex remains a high vertex. “Contract” means contract one edge; this preserves 3-edge-connectivity. The recipe is:

| j | High multigraph on left | High multigraph on right | Extra mark |
|---:|---|---|---|
| 0 | G_(2a) | G_(2a) | none |
| 1 | G_(2a) | promote G_(2a) | join any left high vertex to the promoted vertex |
| 2 | promote G_(2a) | promote G_(2a) | join the two promoted vertices |
| 3 | G_(2a+2) | G_(2a) | one low row leaf at a right high vertex |
| 4 | contract G_(2a+2) | G_(2a+2) | none |

Counting edges gives 12a+[0,3,5,7,10]_j = ceil((12n−1)/5). Without the extra mark, the two base components are oppositely imbalanced by a at j=0,1,2 and a+1 at j=4; at j=3 include the row leaf in the right component and the imbalances are ±(a+1). In this stated range those magnitudes are always ≥2.

A cut of size at most two cannot split the original high vertices inside either 3-edge-connected multigraph. In a subdivided non-promoted component, the only resulting nontrivial cuts of size ≤2 isolate a single low vertex (or the added leaf in row j=3). These have imbalance ±1. At j=1,2 a promoted edge has a three-vertex internal path, low–high–low. The only new internal cut of size two can isolate a contiguous piece of this path. Pieces containing the promoted vertex have imbalance −1,0,1 in its row/column sign convention. But the added joining edge forces such a piece to lie on the same side as the **whole other component**: the internal cut already spends both crossings, and the other base component cannot split at zero cost. Its imbalance of magnitude at least two cannot be canceled by that piece. A cut with no internal split is just the cut between the two components, also unbalanced. In the leaf row, splitting both components would cost at least 1+2>2. These exhaust the potential balanced cuts. All degree-pair tests pass since there is at most one leaf and all other degrees are at least two.

## Exact small orders

For orders 3 through 7 use the following exhaustive incidence reduction. There are no isolates below 3n, and the single possible leaf may be taken to be a row by transposing. Group vertices by low/high degree on each side. Low vertices are independent and have two high neighbors, except the leaf, which has one. Up to relabeling the degree-two low vertices, enumerate the multisets of their neighbor pairs, then the remaining high–high edges. Check the exact graph criterion; any repair graph in scope is listed up to these permitted relabelings. The lower bound limits the search to the listed sizes. This gives budgets 8,10,13,15,17 respectively. The same code also checks the large construction on n=8,…,13.

```js
function certify(n,E,target){
 let R=Array(n).fill(0),C=Array(n).fill(0),g=Array(n).fill(0);
 for(const [i,j] of E){R[i]++;C[j]++;g[i]|=1<<j;}
 R.sort((a,b)=>a-b);C.sort((a,b)=>a-b);if(Math.min(R[0]+R[1],C[0]+C[1])<target)return false;
 const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};const nmax=(1<<n)-1;
 for(let A=1;A<nmax;A++)if(pop(A)<=n/2)for(let B=1;B<nmax;B++)if(pop(A)===pop(B)){
  let cnt=0;for(let i=0;i<n;i++)cnt+=pop(g[i]&((A>>i&1)?nmax^B:B));if(cnt<target)return false;
 }
 return true;
}

function cubic(h){
 const E=[];for(let i=0;i<h;i++)E.push([i,(i+1)%h]);
 for(let i=0;i<h/2;i++)E.push([i,i+h/2]);return {h,E,pin:0,leaf:false};
}
function promote(a){const {h,E}=a,[u,v]=E.shift();E.push([u,h],[h,v]);return {h:h+1,E,pin:h,leaf:false};}
function contract(a){
 let {h,E}=a;const [u,v]=E[0];
 const f=x=>x===v?u:x>v?x-1:x;
 return {h:h-1,E:E.map(([x,y])=>[f(x),f(y)]).filter(([x,y])=>x!==y),pin:0,leaf:false};
}
function bank(n){
 const a=Math.floor(n/5),j=n%5;let L=cubic(2*a),R=cubic(2*a),bridge=false;
 if(j===1){R=promote(R);bridge=true;}
 if(j===2){L=promote(L);R=promote(R);bridge=true;}
 if(j===3){L=cubic(2*a+2);R.leaf=true;}
 if(j===4){L=contract(cubic(2*a+2));R=cubic(2*a+2);}
 const E=[];
 for(const [i,e] of L.E.entries())for(const u of e)E.push([u,R.h+i]);
 for(const [i,e] of R.E.entries())for(const u of e)E.push([L.h+i,u]);
 if(bridge)E.push([L.pin,R.pin]);
 if(R.leaf)E.push([n-1,0]);
 return E;
}
const out=[];
for(let n=8;n<=13;n++){const E=bank(n);
 if(E.length!==Math.ceil((12*n-1)/5)||new Set(E.map(x=>x.join())).size!==E.length||!certify(n,E,3))throw Error(n);
 out.push(E.length);
}
function exactSmall(n,e){
 let seen=0,ans;
 function select(L,k,on,min=0,a=[]){if(ans)return;if(a.length===k){on(a);return;}
  for(let j=min;j<=L.length-(k-a.length);j++){a.push(L[j]);select(L,k,on,j+1,a);a.pop();}}
 function lists(high,low,leaf,on){
  if(ans)return;const D=[],S=[];for(let i=0;i<high;i++){S.push([i]);for(let j=i+1;j<high;j++)D.push([i,j]);}
  const A=[];function g(b){if(ans)return;if(A.length===low){on(A);return;}
   for(let u=(leaf&&A.length===1?0:b);u<D.length;u++){A.push(D[u]);g(u);A.pop();}}
  if(leaf){for(const w of S){A.push(w);g(0);A.pop();}}else g(0);
 }
 for(let r=1;r<=n;r++)for(let c=1;c<=n;c++)for(let l=0;l<=1;l++){
  const h=r+c;if(ans||2*n+Math.ceil(h/2)>e||l&&r===n)continue;
  const x=e-(4*n-2*h-l);if(x<0||x>r*c)continue;
  const rect=Array.from({length:r*c},(_,j)=>[Math.floor(j/c),j%c]);
  lists(c,n-r,l,L=>lists(r,n-c,0,R=>select(rect,x,H=>{
   const edges=H.slice();for(let i=0;i<L.length;i++)for(const j of L[i])edges.push([r+i,j]);
   for(let j=0;j<R.length;j++)for(const i of R[j])edges.push([i,c+j]);
   const D=Array(n).fill(0),C=Array(n).fill(0);for(const [i,j] of edges){D[i]++;C[j]++;}
   if(D.slice(0,r).some(x=>x<3)||C.slice(0,c).some(x=>x<3))return;seen++;
   if(certify(n,edges,3))ans=edges;
  })));
 }
 return {n,e,seen,ans:ans??null};
}
const small=[];for(let n=2;n<=7;n++){
 for(let e=Math.ceil((12*n-1)/5);e<=Math.min(n*n,30);e++){
  const z=exactSmall(n,e);small.push(z);if(z.ans)break;
 }
}
if(out.join()!=="19,22,24,27,29,31")throw Error("large");
if(JSON.stringify(small.map(x=>[x.n,x.e,x.seen,!!x.ans]))!=="[[3,7,0,false],[3,8,1,true],[4,10,7,true],[5,12,5,false],[5,13,1,true],[6,15,1,true],[7,17,4,true]]")throw Error("small");
```
