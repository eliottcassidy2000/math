# Two-axis contact erasure: positive-only versus signed reports

For the [24-tile integer layout](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv), retain the fixed (16128\times13200) boundary, labeled tile-to-coordinate incidences, positive tile sizes, and all authentic width and half-height residues modulo (a,b), respectively. The feasible objects are tilings; we do not require their areas to remain equal or their shapes distinct. Distinguish two reports: **positive-only** asks named contacts to persist but does not prohibit new ones; **signed** also certifies the absence of every other positive-length side contact.

* In the clean rigidity region (a\ge2688,b\ge1650), all signed reports survive any one erasure. At the corner, dropping both reports of either pair `{13:16,8:17}` or `{12:14,11:18}` revives a rival; each pair consists of one present and one absent contact. In particular one wrong signed report is not correctable there.
* For positive-only reports the one-erasure region is strictly smaller: **(a\ge4200,b\ge2304)**. The only positive erasures that can matter in the clean rectangle are **13:16** on the width side and **12:14** on the height side.
* Erasing 13:16 gives three alternatives for every (2688\le a<4200), all acquiring 8:17. Erasing 12:14 gives three alternatives at (1650\le b<1760), one at (1760\le b<2304), and none above. Every height rival acquires **11:18**. This is the height counterpart to the [width-only signed two-contact certificate](https://github.com/eliottcassidy2000/math/blob/79704dc63b83268e9d7100dd70f385d37cd5784b/research/mondrian-24-cutoff-two-contact-erasure-certificate.md).

## Why the two axes separate

By the [clean directed pinning proof](https://github.com/eliottcassidy2000/math/blob/18d19eb9f5820f42f1e38433514b056339fa70ac/research/mondrian-24-contact-pinning-one-positive-side.md), every coordinate moves by an integer multiple of its axis modulus. A fixed positive contact of two tiles implies two strict cross-endpoint comparisons on its transverse axis. Any positive-length side contact in the source chart has just one transverse axis. Tile positivity contributes further comparisons on both axes, none of which can be erased. Thus, if one present contact is erased, the other axis still has its clean proof. If only an absent contact is erased, all positive comparisons remain.

For one axis, use forward edges (x\to y) for the comparisons. If (m) is that axis modulus, an edge enforces the integer inequality
[
u_x-u_y\le\left\lfloor\frac{y-x-1}{m}\right\rfloor.
]
At the corner, in the short-edge graph (zero right-hand side), the only named-contact deletions that leave an internal vertex without an incoming or outgoing edge are 13:16 and 12:14 on their respective axes; this local test suffices because edges strictly increase authentic coordinate, hence a predecessor and a successor at each vertex give paths to both boundaries. The same local test has no failures after increasing the corresponding moduli to 4200 and 2304, and cannot fail later. This is the directed version of the [atlas cut-geodesic reachability distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/marked-tournament-projection/reachability-star-and-cut-geodesics.md).

For the two exceptional deletions, weighted shortest paths from the left/bottom anchor bound a coordinate's shift below and paths to the other anchor bound it above. At the corner all shifts are zero except the width triple (3456,5040,6888), with possible shifts 0 or +1, or the half-height triple (3945,5225,6105), with shifts 0 or −1. The inequalities on the triples permit suffixes of the width triple and prefixes of the height triple. Increasing the modulus can only tighten the same weighted inequalities. The replay below checks every remaining integer modulus up to the hard positivity bounds, all comparisons, both geometric area coverage and disjointness, and the entire signed contact delta. The equality cases therefore do not rely on counting algebraic candidates that fail to tile. For example at (b=1650), moving just half-height coordinate 3945 down by 1650 loses 12:14 but creates 11:18.

No two wrong reports are needed to manufacture ambiguity at the corner: the authentic chart and a rival whose signed words differ in exactly two entries have intersecting one-error balls. No claim is made here about a corrupted **tile-size residue** or about an equal-area rival.

## Exact replay (plain JavaScript)

```js
console.log((()=>{
const C="[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]]";
const T=JSON.parse(C).map(([id,x,y,w,h])=>({id,s:[x,y/2],t:[x+w,(y+h)/2]})), E=[[],[]], dims=[16128,6600], overlap=(a,b,e)=>Math.min(a.t[e],b.t[e])-Math.max(a.s[e],b.s[e]);
for(const a of T)for(let e=0;e<2;e++)E[e].push([a.s[e],a.t[e],0]);
const K=['dummy'];
for(const a of T)for(const b of T)if(a.id<b.id)for(let d=0;d<2;d++){
 const e=1-d;if((a.t[d]===b.s[d]||b.t[d]===a.s[d])&&overlap(a,b,e)>0){
 const k=K.length;K.push(a.id+':'+b.id);
 E[e].push([a.s[e],b.t[e],k],[b.s[e],a.t[e],k]);
 }
}
const V=E.map(q=>[...new Set(q.flatMap(([a,b])=>[a,b]))].sort((a,b)=>a-b).slice(1,-1));
function crit(d,limit,kill=undefined){
 const items=[];
 for(const u of V[d])for(const side of [0,1]){
   const src=E[d].filter(a=>a[side]===u&&a[2]!==kill).sort((p,q)=>(p[1]-p[0])-(q[1]-q[0]));
   const base=src[0][1]-src[0][0];
   const other=src.find(a=>a[2]!==src[0][2])||null;
   const value=!src[0][2]?base:other?Math.min(other[1]-other[0],...src.filter(a=>!a[2]).map(a=>a[1]-a[0])):Infinity;
   items.push({u,side,base,value,labels:src.filter(a=>a[1]-a[0]<=limit).map(a=>K[a[2]])});
 }return items;
}

const V0=(d)=>[0,...V[d],dims[d]];
function census(d,m,omit){
 const vs=V0(d), es=E[d].filter(a=>K[a[2]]!==omit);
 const L=new Map(vs.map(x=>[x,Infinity])), U=new Map(L);L.set(0,0);U.set(dims[d],0);
 for(const v of vs)for(const [x,y] of es)if(x===v)L.set(y,Math.min(L.get(y),L.get(x)+Math.floor((y-x-1)/m)));
 for(const v of vs.slice().reverse())for(const [x,y] of es)if(y===v)U.set(x,Math.min(U.get(x),U.get(y)+Math.floor((y-x-1)/m)));
 const Z=new Map([[0,0],[dims[d],0]]), valid=[];
 function rec(i){
  if(i<V[d].length){const u=V[d][i];for(let t=-L.get(u);t<=U.get(u);t++){Z.set(u,t);rec(i+1);}return;}
  if(es.some(([x,y])=>y-x+m*(Z.get(y)-Z.get(x))<=0))return;
  const R=T.map(a=>({id:a.id,s:a.s.map((p,i)=>i===d?p+m*Z.get(p):p),t:a.t.map((p,i)=>i===d?p+m*Z.get(p):p)}));
  let con=[];
  for(const a of R)for(const b of R)if(a.id<b.id){const w=overlap(a,b,0),h=overlap(a,b,1);if(w>0&&h>0)return;if(!w&&h>0||!h&&w>0)con.push(a.id+':'+b.id);}
  if(R.reduce((n,a)=>n+(a.t[0]-a.s[0])*(a.t[1]-a.s[1]),0)!==dims[0]*dims[1])return;
  valid.push({move:[...Z].filter(([,t])=>t),removed:K.slice(1).filter(k=>!con.includes(k)),added:con.filter(k=>!K.includes(k))});
 }rec(0);return {bounds:V[d].filter(u=>L.get(u)||U.get(u)).map(u=>[u,-L.get(u),U.get(u)]),valid};
}
const matches=(d,m)=>K.slice(1).filter(k=>!V[d].every(v=>[0,1].every(side=>E[d].some(a=>a[side]===v&&a[1]-a[0]<=m&&K[a[2]]!==k))));
if(matches(0,2688).join()!=="13:16"||matches(1,1650).join()!=="12:14"||matches(0,4200).length||matches(1,2304).length)throw "short comparisons";
for(const [d,lo,hi,drop,add] of [[0,2688,4200,"13:16","8:17"],[1,1650,2304,"12:14","11:18"]]){
 for(let m=lo;m<=hi;m++){
  const c=census(d,m,drop),r=c.valid.filter(v=>v.move.length),n=d===0?(m<4200?3:0):(m<1760?3:m<2304?1:0);
  if(r.length!==n||r.some(v=>v.removed.join()!==drop||v.added.join()!==add))throw [d,m,c];
 }
}
return "All contact and rival checks passed";
})());
```
