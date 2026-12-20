# Mixed vertex and face erasures in the Paley elliptic apex link

The [pure face-edit theorem](https://github.com/eliottcassidy2000/math/blob/9e080f8e2f85bc85e17aa47d097c9699843d27a8/research/weil-paley-elliptic-apex-link-connectivity-and-corrupt-face-recovery.md) identifies the link's minimum degree δ as its edge-connectivity threshold. The [mixed reachability theorem for regular tournaments](https://github.com/eliottcassidy2000/math/blob/5f963e92207fe5c5070f251d27721352f8e47004/research/erdos-regular-tournament-mixed-vertex-arc-topology.md) suggests asking the same question for this bipartite link instead of for the original directed graph.

**Theorem.** For every monic rootless cubic over a prime field F_p with p≡3 mod 4 and p≥7, the apex link's vertex connectivity is also δ, taking it as zero if disconnected. The minimum link-edge deletions after k chosen vertex deletions is exactly δ−k for 0≤k≤δ. As in the pure edge proof, for a *named, retained apex*, fewer than δ−k link insertions or deletions suffice to recover the true shore partition on all surviving vertices. One original apex arrow to a survivor can orient those shores.

## Large fields

Write X,Y for the two cubic-sign shores and A,B for their sizes. Regularity of the Paley tournament gives exactly AB/2 link edges, so δ≤min(A,B)/2≤p/4. Hasse gives A,B≥p/2−√p and δ≥p/4−√p+1/4.

If k_X+k_Y<δ vertices are erased and the link separates, both parts of a separating partition contain both signs: every remaining vertex has a surviving neighbor. In each part at least δ−k_Y members of Y are required by any member of X in that part, and at least δ−k_X members of X are required by a member of Y. Assume k_X≥k_Y by swapping labels if needed. One of the two parts contains at least (A−k_X)/2 surviving members of X. Together with the other part's Y members this gives an empty link rectangle of area at least (A−k_X)(δ−k_Y)/2. The Paley norm precludes a one-direction rectangle of area greater than p.

To bound this area below set a=δ−1 and l=k_X. Since k_Y≤min(l,a−l), twice the area is at least (A−l)(δ−min(l,a−l)). For 0≤l≤a/2 both factors decrease and are nonnegative. On a/2≤l≤a the expression is the concave quadratic (A−l)(l+1), whose minimum is at an endpoint. Bounding both endpoints by A≥p/2−√p and δ≤p/4 shows that the area is at least the lesser of
```
(3p/8−√p)(p/4−√p)/4,
(p/4−√p)^2/2.
```
Both exceed p for p≥103 (divide by p and use √p, for which the positive factors are increasing). The next eligible prime after 83 is 103, so this covers every remaining p.

## Small fields and mixed cost

The replay first checks the same rectangle criterion at the exact shore sizes and δ of each scaling orbit. Center the two indicator vectors when applying the Paley norm: a one-direction rectangle of sizes u,v must satisfy uv(p−1)+p(u+v)≤p². That sharper bound alone certifies all charts from 59 to 83. At the other charts, take a minimum-degree pivot. A separating vertex set avoiding it would separate it from a non-neighbor. If a minimum separating set contains the pivot, two surviving neighbors of the pivot lie in different components (otherwise leaving the pivot in the graph still separates). Thus the displayed candidate pairs are exhaustive. For them a vertex-split flow with unit internal vertex capacity checks δ disjoint internal paths. Scaling normalization and the cubic signs are as in the edge-cut theorem.

If k vertex deletions and e edge deletions disconnect the link with k+e<δ, take a new separating partition. Delete one endpoint on the larger side for each original crossing edge. This side has more than e vertices, since e<δ−k≤p/4−k, so some vertex remains on both sides. This would disconnect by fewer than δ vertex deletions, contradiction. Equality is attained by isolating a minimum-degree vertex: delete k neighbors and then its remaining δ−k edges. The same counting of incorrect monochromatic edges as in the pure edge theorem decodes the surviving shores at fewer than δ−k arbitrary edge edits.

## Marked elliptic consequence

The unmarked surviving shore partition alone does not report what signs were lost. With fixed Paley field labels, however, **for p≥71 the full trace is still recovered with k deletions and fewer than δ−k link edits**, provided the retained apex is named and one authentic surviving apex arrow is supplied. Indeed, two distinct monic rootless cubics over F_p are coprime irreducibles, and y²=fg is a monic squarefree genus-two curve with two rational points at infinity. The Weil bound gives |Σχ(fg)|≤4√p+1, so the two sign charts differ at at least (p−4√p−1)/2 vertices. For p≥71 this exceeds p/4≥δ. Thus the oriented surviving signs identify the original cubic among the finite marked charts. One may simply enumerate the p³ monic cubics; this observation is not a hardness or cryptographic claim. The unmarked graph result does not need field labels, but the conclusion about erased signs uses them.

## Replay

```js
const Qs=(()=>{
const out=[];
for(const p of [7,11,19,23,31,43,47,59,67,71,79,83]){
const Q=new Int8Array(p).fill(-1);Q[0]=0;for(let v=1;v<p;v++)Q[v*v%p]=1;const seen=new Uint8Array(p*p);let t=0,s=0,needed=[];
for(let a=0;a<p;a++)for(let b=0;b<p;b++){
if(seen[a*p+b])continue;const sign=Array.from({length:p},(_,x)=>Q[(x*x*x+a*x+b)%p]);if(sign.includes(0))continue;
for(let c=1;c<p;c++)seen[(a*c*c%p)*p+b*c*c*c%p]=1;
const A=sign.filter(s=>s>0).length,B=p-A;
const E=sign.map((s,x)=>sign.map((t,y)=>t===-s&&Q[(y-x+p)%p]===s?y:-1).filter(y=>y>=0)),q=Math.min(...E.map(v=>v.length));
let good=true;
const reject=(x,y)=>x*y*(p-1)+p*(x+y)>p*p;
for(let kx=0;kx<q;kx++)for(let ky=0;ky+kx<q;ky++){
const u=Math.ceil((A-kx)/2),v=Math.ceil((B-ky)/2);
if(!reject(u,q-ky)&&!reject(q-kx,v))good=false;
}
t++;if(good)s++;else needed.push([a,b,q]);
}
out.push([p,t,s,needed]);}return out;
})();
const result=(()=>{
function flow(E,s,t,d){
 const n=E.length,N=2*n,G=Array.from({length:N},()=>[]),es=[];
 const ad=(a,b,c)=>{G[a].push(es.length);es.push([b,c]);G[b].push(es.length);es.push([a,0]);};
 for(let i=0;i<n;i++){ad(2*i,2*i+1,1);for(const j of E[i])ad(2*i+1,2*j,d);}
 s=2*s+1;t=2*t;let max=0;
 while(max<d){
 const lev=Array(N).fill(-1),q=[s];lev[s]=0;
 for(const u of q)for(const id of G[u]){const [v,c]=es[id];if(c>0&&lev[v]<0){lev[v]=lev[u]+1;q.push(v);}}
 if(lev[t]<0)break;
 const at=new Uint16Array(N);
 function push(u,w){if(u===t)return w;while(at[u]<G[u].length){const id=G[u][at[u]],[v,c]=es[id];
 if(c&&lev[v]===lev[u]+1){const f=push(v,Math.min(c,w));if(f){es[id][1]-=f;es[id^1][1]+=f;return f;}}at[u]++;}return 0;}
 let f;while(max<d&&(f=push(s,d-max)))max+=f;
 }return max;
}
const summary=[];for(const [p,t,s,L] of Qs){let flows=0,fail=[];
const Q=new Int8Array(p).fill(-1);Q[0]=0;for(let v=1;v<p;v++)Q[v*v%p]=1;
for(const [a,b,d] of L){const sign=Array.from({length:p},(_,x)=>Q[(x*x*x+a*x+b)%p]);const E=sign.map((s,x)=>sign.map((t,y)=>t===-s&&Q[(y-x+p)%p]===s?y:-1).filter(y=>y>=0));
const pivot=E.findIndex(y=>y.length===d);let pairs=E.map((_,i)=>i).filter(i=>i!==pivot&&!E[pivot].includes(i)).map(i=>[pivot,i]);const N=E[pivot];
for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++)pairs.push([N[i],N[j]]);
for(const [u,v] of pairs){const k=flow(E,u,v,d);flows++;if(k<d){fail.push([a,b,u,v,k,d]);break;}}
}summary.push([p,flows,fail]);}return summary;
})();
if(result.map(x=>x[1]).join()!=="10,36,140,178,325,145,110,0,0,0,0,0"||
 result.some(x=>x[2].length))throw Error(JSON.stringify(result));
```
