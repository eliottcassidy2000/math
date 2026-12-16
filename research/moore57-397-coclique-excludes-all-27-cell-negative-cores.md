# The 397-coclique negative core cannot have 27 cells

**Conditional finite exclusion.** Assume a degree-57 diameter-two Moore graph and a 397-vertex coclique in a marked edge grid. The [26-cell core is impossible](https://github.com/eliottcassidy2000/math/blob/50fa049365da141f97459c60666d0f8acc0ae271/research/moore57-negative-core26-excluded-by-a-bank.md), and for 27 cells the [full heavy rectangle](https://github.com/eliottcassidy2000/math/blob/72fc229583741a1478d89a8d46dcbbe974c2bb28/research/moore57-27-negative-core-cannot-fill-heavy-rectangle.md) and [one hole](https://github.com/eliottcassidy2000/math/blob/938ca2715a2331cd99d088c1ef6da364c9833ed9/research/moore57-27-negative-core-one-hole-excluded.md) are already excluded. The two-hole case below also fails. Thus the negative core must have **28–31 cells**. Neither the 397-coclique nor degree-57 existence is settled.

## Six coordinate layouts, without assuming a wing graph

By the [line profiles](https://github.com/eliottcassidy2000/math/blob/a334e7b4a92970a0fbfb3e60251c78fb3ec85a66/research/ramanujan_moore57_grid397_row_column_defect_rigidity.md) and [unit-core bounds](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md), exactly five lines on each axis are heavy in a 27-cell case and each must hold at least five negative cells. Two holes leave 23 interior cells, hence exactly two sites on exterior rows and exactly two on exterior columns, with neither pair intersecting. The exterior-row sites must replace the two deficiencies on the named heavy columns, counting multiplicity; the exterior-column sites similarly replace the deficiencies on the heavy rows. Consequently the only coordinate choices, after transposition and line permutation, are:
- two holes in the same heavy row, with exterior-row coordinates either equal or distinct (the exterior-column coordinates must be distinct to avoid a duplicate site);
- holes in distinct rows and columns, with equal or distinct exterior coordinates chosen independently on the two axes.

Every interior core site has degree at least four in the core; each of the four wings has degree at least five. Every edge and every length-two path must connect sites on distinct lines: equal-line endpoints already have their unique common neighbor at the line head. The induced core has no triangles or four-cycles. For a vertex v, girth implies the count of direct and two-step targets is exactly the sum of its neighbors' core degrees. Hence
```
sum_(u adjacent v) deg(u) ≤ number of core sites on neither line of v.
```
The replay uses only those necessary conditions. In particular it does not assume the [independently proved wing forest and degree-five rule](https://github.com/eliottcassidy2000/math/blob/191405d752714b3d2979f465ca832869ca12a2cf/research/moore57-397-coclique-27-two-hole-wing-forest.md), which could shorten the search.

## Exhaustive check

First enumerate all six-bit wing-edge masks. Then assign each wing its complete interior neighbor set, respecting line capacity and partial girth. With the wings fixed, recursively choose an interior vertex of degree below four with fewest surplus candidates, and branch over subsets of its currently allowed neighbors sufficient to bring it to four. Any genuine core survives along one such branch: its chosen edges can be added one subset at a time, while all prunes are monotone necessary restrictions. There is no need to add edges once every degree minimum has been reached; finding any such partial witness would stop the exclusion. The radius check credits as yet unspecified degrees only at their minimum. No candidate branch reached the explicit continuation cap.

| Hole shape | Exterior row/column flags (1 = distinct) | Entered interior search nodes | Survivors |
|---|---|---:|---:|
| Same row | 0,1 | 6,624 | 0 |
| Same row | 1,1 | 22,272 | 0 |
| Separate lines | 0,0 | 15,342 | 0 |
| Separate lines | 0,1 | 33,174 | 0 |
| Separate lines | 1,0 | 33,000 | 0 |
| Separate lines | 1,1 | 107,010 | 0 |

The following replay uses exact 27-bit sets and integer counts. The methods do not prescribe which vertices outside the core can serve as witnesses; excluding even this relaxed core search suffices.

```js
const R=n=>Array.from({length:n},(_,i)=>i);
function solve(hole,xs,ys){
 const Q=R(25).filter(i=>!hole.includes(i)).map(i=>[i/5|0,i%5]), p=hole.map(i=>[i/5|0,i%5]);
 const C=Q.concat([[5,p[0][1]],[5+xs,p[1][1]],[p[0][0],5],[p[1][0],5+ys]]);
 if(new Set(C.map(q=>q.join())).size!==27)return null;
 const N=27, W=[23,24,25,26], M=R(23);
 const dif=(a,b)=>C[a][0]!==C[b][0]&&C[a][1]!==C[b][1];
 const bits=a=>a.reduce((z,x)=>z|(1<<x),0);
 const allowed=R(N).map(i=>bits(R(N).filter(j=>dif(i,j))));
 const max=W.map(v=>Math.min(new Set(C.filter((_,j)=>dif(v,j)).map(a=>a[0])).size,new Set(C.filter((_,j)=>dif(v,j)).map(a=>a[1])).size));
 const cap=W.map(v=>R(N).filter(j=>dif(v,j)).length);
 const adj=R(N).fill(0), dg=R(N).fill(0);
 function put(i,j){adj[i]^=1<<j;adj[j]^=1<<i;const d=adj[i]>>j&1?1:-1;dg[i]+=d;dg[j]+=d;}
 function can(i,j){if(!dif(i,j)||(adj[i]>>j&1)||(adj[i]&adj[j])||(adj[i]&~allowed[j])||(adj[j]&~allowed[i]))return false;for(let t=adj[i];t;t&=t-1){let k=31-Math.clz32(t&-t);if(adj[k]&adj[j])return false;}return true;}
 const ep=[];for(const i of W)for(const j of W)if(i<j)ep.push([i,j]);
 let totals={},examples={}, wingProfiles=0,calls=0,inner=0, win=false,exhausted=false;
 function pathOK(assigned){
  for(let h=0;h<4;h++){let v=W[h],deg=assigned[h]?dg[v]:Math.max(5,dg[v]);let min4=4*deg;
   for(let j=0;j<4;j++)if(adj[v]>>W[j]&1)min4+=(assigned[j]?dg[W[j]]:5)-4;
   if(min4>cap[h])return false;
  }return true;
 }
 const geo=R(N).map(i=>R(N).filter(j=>dif(i,j)).length);
 function bound(){
  for(let i=0;i<N;i++){let s=4*Math.max(dg[i],i<23?4:5);for(let j=adj[i];j;j&=j-1){let k=31-Math.clz32(j&-j);s+=Math.max(dg[k],k<23?4:5)-4;}if(s>geo[i])return false;}return true;
 }
 function inside(){
  if(++inner>3000000){exhausted=true;return false;}
  let b=null,v=-1;
  for(const i of M)if(dg[i]<4){
   let c=M.filter(j=>can(i,j));
   if(c.length<4-dg[i])return false;
   if(!b||c.length-(4-dg[i])<b.length-(4-dg[v])){b=c;v=i;}
  }
  if(!b)return true;
  function rec(start,left){
   if(!left)return inside();
   for(let j=start;j<=b.length-left;j++)if(can(v,b[j])){
    put(v,b[j]);if(bound()&&rec(j+1,left-1))return true;put(v,b[j]);if(exhausted)return false;
   }
   return false;
  }
  return rec(0,4-dg[v]);
 }
 function work(h,assigned,mm){
  if(win||exhausted)return;
  calls++;
  if(h===4){if(bound()&&inside()){win=true;totals[mm]=(totals[mm]??0)+1;examples[mm]??={C,adj:adj.slice(),dg:dg.slice()};}return;}
  const v=W[h],cand=M.filter(i=>can(v,i));
  const low=Math.max(5-dg[v],0), high=max[h]-dg[v];
  function rec(a,num){if(num>=low){assigned[h]=true;if(pathOK(assigned))work(h+1,assigned,mm);assigned[h]=false;}
    if(num===high)return;
    for(let t=a;t<cand.length;t++){if(cand.length-t+num<low)break;const j=cand[t];if(can(v,j)){put(v,j);rec(t+1,num+1);put(v,j);}}
  }if(high>=low)rec(0,0);
 }
 for(let q=0;q<64;q++){
  let added=[],ok=true;for(let l=0;l<6;l++)if(q>>l&1){const [i,j]=ep[l];if(!can(i,j)){ok=false;break;}put(i,j);added.push([i,j]);}
  if(ok&&pathOK([false,false,false,false])){wingProfiles++;work(0,[false,false,false,false],q);}
  for(const [i,j] of added)put(i,j);
 }
 return {hole,xs,ys,ep,C,wingProfiles,calls,totals,examples,inner,exhausted};
}
let results=[];for(let hole of [[0,1],[0,6]])for(let x of [0,1])for(let y of [0,1]){let a=solve(hole,x,y);if(a)results.push(a);}
const expected=[6624,22272,15342,33174,33000,107010];
if(results.length!==expected.length)throw Error("layout count");
results.forEach((r,i)=>{
 if(r.inner!==expected[i]||r.exhausted||Object.keys(r.totals).length)
   throw Error(JSON.stringify(r));
 console.log(r.hole,r.xs,r.ys,r.inner);
});
```
