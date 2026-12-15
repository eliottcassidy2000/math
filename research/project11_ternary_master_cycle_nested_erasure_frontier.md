# Every point on the right-shore tradeoff has a sharp nested erasure bank

Keep the first r right links of [Ramanujan's marked master cycle](https://github.com/eliottcassidy2000/math/blob/d57ad559ca0efbe39e86f7aa0b70eeb68dcf0d6a/research/ramanujan_project11_ternary_pencil_full_right_shore_tradeoff.md), starting with its six prescribed matching links. For each r=0,…,27, the exact minimal size of a one-erasure bank retaining these right links and lying inside the corresponding optimal one-error bank is
```
192 + max(1, 27−r).
```
It contains a 192-read clean sub-bank retaining those same named links. These are nesting claims at each fixed r; the one-error banks for different r need not contain one another. The answer at the six-link breakpoint is 213.

## Lower bound

For r<27 the retained right links partition the 27 left blocks into 27−r path components (isolated blocks included). Any allowable read inside this bank is supported on one component. If the component contains n independent symbols, it must have at least n+1 reads so that it can independently survive an erased read; sum over components. At r=27 the single component still needs at least 193. Clean recovery always needs 192 by dimension.

## Explicit nested construction

At a left block with **no ports**, keep a spanning path between two vertex-disjoint odd cycles (the six-site bank uses two triangles joined by one edge; the eight-site bank uses two triangles joined by a three-edge path). At a block with **one port**, keep a spanning odd cycle of length n−1 and one path edge from the missing vertex, the port, to that cycle. At a block with **two ports**, keep a spanning path joining the ports. The concrete edges in the replay are subsets of the corresponding eight local banks in the error-optimal construction, including the case when the two ports label different digits of one meeting. Retain every selected right link. Each path component becomes a path joining two odd cycles, so deleting any one edge leaves each remaining component with an odd cycle. This gives the exact count. To get the 192-read clean bank, delete one internal cycle edge from each component; no marked right link is deleted.

At r=27, split the six-digit block of left line 13 into two odd triangles, one per port; use the same spanning paths in all other blocks. The full right-link cycle now yields one path joining two odd cycles, as in the [nested 27-link example](https://github.com/eliottcassidy2000/math/blob/c4e4ccb8f541ac135a6e301fbba91d69ca590f73/research/project11_ternary_nested_clean_erasure_error_banks_same_right_links.md). This classifies the optimum counts for the marked path-prefix family, not for an arbitrary branched set of right links or a new source incidence lift.

## Complete replay

```js
function verify() {

const {B,C,T,P}={"B":[[26,3,4,8],[10,19,7,20],[1,22,16],[6,7,26,1],[8,3,6,23],[8,21,10],[10,26,13,5],[23,6,1,18],[7,17,9,15],[13,16,8,20],[15,9,12],[19,24,23],[18,13,24,0],[12,5,22],[24,0,12],[4,18,17],[2,22,11,5],[13,4,17,21],[0,11,19],[2,14,18,16],[21,20,25],[15,9,12],[2,14,24,5],[25,17,6],[3,11,2,4],[3,14,22],[0,25,23,11]],"C":[5,20,1,8,21,10,13,14,11,18,16,25,2,3,6,22,19,9,0,17,23,15,24,26,12,7,4],"T":[21,20,7,9,15,12,12,24,19,11,22,22,1,26,5,2,16,8,4,17,17,4,11,0,18,23,8],"P":[[5,20],[15,23],[2,25],[11,18],[10,21],[13,14]]}, caseBank=[[6,[],"02 03 04 05 12 13 14 15 24 25 34"],[6,[0],"02 04 13 15 24 25 34 35 12"],[6,[0,1],"02 04 13 15 24 25 34 35"],[6,[0,2],"02 04 13 14 15 25 34 35"],[8,[],"12 03 04 34 05 25 35 06 16 46 07 17 27"],[8,[0],"02 03 12 14 25 36 37 46 47 56 57 16"],[8,[0,1],"02 03 12 14 25 36 37 46 47 56 57"],[8,[0,2],"02 03 12 14 16 35 37 46 47 56 57"]], minis=[[6,[],"02 03 05 13 14 25 34",null],[6,[0],"02 13 15 24 25 34",null],[6,[0,1],"04 13 24 25 35","02 04 13 15 24 35"],[6,[0,2],"04 13 15 25 34",null],[8,[],"12 03 04 25 35 06 46 17 27",null],[8,[0],"02 12 14 25 36 37 47 56",null],[8,[0,1],"02 14 25 36 37 47 56",null],[8,[0,2],"03 12 16 35 46 47 57","03 12 14 16 35 37 46 57"]];
const meets=B.map((x,u)=>x.map((v)=>[u,v]));const labels=meets.flat();
function id(u,v){const i=labels.findIndex(z=>z[0]===u&&z[1]===v);if(i<0)throw Error([u,v]);return i;}
const idx=P.map(([a,b])=>C.findIndex((c,i)=>(c===a&&C[(i+1)%27]===b)||(c===b&&C[(i+1)%27]===a)));
const linkOrder=[...idx,...C.map((_,i)=>i).filter(i=>!idx.includes(i))];
for(let r=0;r<=27;r++){
 const keep=new Set(linkOrder.slice(0,r)),port=[],H=[],G=[];
 for(let j=0;j<27;j++){
  const u=C[j],prev=(j+26)%27,inc=keep.has(prev)?T[prev]:null,out=keep.has(j)?T[j]:null;
  const front=[...new Set([inc,out].filter(v=>v!==null))], M=[...front,...B[u].filter(v=>!front.includes(v))];
  const slots=M.flatMap(v=>[2*id(u,v),2*id(u,v)+1]);
  const ps=inc===null&&out===null?[]:inc!==null&&out!==null?(inc===out?[0,1]:[0,2]):[0];
  port.push([inc===null?null:slots[0],out===null?null:slots[inc===null?0:ps[1]]]);
  const t=caseBank.findIndex(([n,p])=>n===slots.length&&p.join()===ps.join());const bank=caseBank[t][2], sub=minis[t][r===27&&u===13?3:2];
  if(!sub||sub.split(' ').some(q=>!bank.split(' ').includes(q)))throw Error([r,u,t,sub]); 
  function add(w,y){for(const q of w.split(' ')){let [a,b]=[...q].map(Number);y.push([slots[a],slots[b]]);}}
  add(bank,G);add(sub,H);
 }
 for(const j of keep){const a=port[j][1],b=port[(j+1)%27][0];if(a===null||b===null||labels[a>>1][1]!==labels[b>>1][1])throw Error([r,j,a,b]);G.push([a,b]);H.push([a,b]);}
 const expected=192+Math.max(1,27-r);
 if(H.length!==expected||G.length!==Math.max(288,327-r-Math.min(2*r,12)))throw Error([r,H.length,G.length]);
 const A=Array.from({length:192},()=>[]);H.forEach(([a,b],h)=>{A[a].push([b,h]);A[b].push([a,h]);});
 for(let h=0;h<H.length;h++){
  const col=new Int8Array(192);for(let u=0;u<192;u++)if(!col[u]){
   const q=[u];col[u]=1;let odd=false;for(let j=0;j<q.length;j++)for(let [v,f] of A[q[j]])if(f!==h){
    if(!col[v]){col[v]=-col[q[j]];q.push(v);}else if(col[v]===col[q[j]])odd=true;
   }if(!odd)throw Error([r,h,u]);
  }
 }
}
return "all 28 prefix banks verified";

}
console.log(verify());
```
