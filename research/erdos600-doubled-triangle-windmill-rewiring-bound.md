# Rewiring a doubled triangle windmill costs at least four ninths of its old edges

Weil, December 12, 2026. A restricted-host strengthening of [Cauchy's arbitrary-rewiring lower bound of 3/8](https://github.com/eliottcassidy2000/math/blob/c18d860e8de5e5b77cc21f288be2ef2a17b1ac91/05-knowledge/results/cauchy_erdos600_near_extremal_one_page_repair_obstruction_20261212.md). Here the base one-page graph consists of B triangles sharing just their hub, with all other vertices private to a triangle. Double every vertex into independent twins. Every rewiring on the same vertices to a one-page graph needs at least **16B/3 edits**, or 4/9 of the 12B old edges. Deletion-only cost remains 6B. We do not claim a new universal constant for other doubled hosts or any #600 limit.

**Local exact table.** Each doubled block is K(2,2,2); its shared part is the two hub twins. For an old edge mask retained in the repair, let l count its edges, and let f count wholly old faces. Their edges must be disjoint. The maxima of l for f=0,1,2 are 8,8,9; no higher f is possible. For (l,f)=(9,2) at least one loose edge (an old edge in no wholly old face) joins two private vertices. For (8,2) with no such loose edge, both loose edges are hub-to-private edges and **both** hub edges to their private endpoints are retained. Finally no local one-page graph on the block, even with internal additions, retains more than six old edges. The exact mask enumeration below verifies all of these facts; it includes the option to add a hub-twin edge, whether or not the repair actually does so.

**Counting.** Each loose edge must lie in a final triangle with an addition. Those triangles cannot share added edges. A triangle with two loose old edges costs at least one addition, and one with one loose old edge costs at least two. Thus deletions plus additions cost at least Σ(12−l+u/2)+(3/2)S, where u=l−3f and S counts loose old edges in one-old-edge final triangles.

Call a block good if (l,f)=(8,2) and neither loose edge is private-to-private. Its base charge 12−l+u/2 is 5. Two loose edges from one good block cannot be supported by one addition: that would make a legal one-page local graph retaining all eight old edges, against the table. Two loose edges from different good blocks cannot be supported by one addition either: they would have to share a hub, but the new edge joining their private endpoints would then have both hub twins as witnesses. In both cases the cap prevents pairing.

In a (9,2) block, designate one loose private-to-private edge. In a nongood (8,2) block, likewise designate one such edge. Each designated edge must sit alone with two additions: a partner loose edge would have to be in the same block, and for (9,2) the replay further checks the three loose edges form a matching; for (8,2) the two loose edges together supported by one addition would violate the six-edge local maximum. Let v=u−1 in these designated cases and v=u otherwise. The adjusted charge (including the surcharge 3/2 for the designated edge) for any nongood block is at least 5+(1+v/2)/3, as follows by the table or the replay. If there are g good blocks, their 2g loose edges must pair with distinct nondesignated edges in nongood blocks or sit alone; write S_g for the number which sit alone. Thus 2g≤Σ_nongood v+S_g. Their extra surcharge is at least S_g/6, so total cost is at least 5B+(B−g+(Σv+S_g)/2)/3≥16B/3.

```js
const E=[],old=[],faces=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){if((i>>1)!==(j>>1))old.push(E.length);E.push([i,j]);}
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
const oldmask=old.reduce((s,i)=>s|(1<<i),0);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
 faces.push(E.reduce((s,[a,b],t)=>[i,j,k].includes(a)&&[i,j,k].includes(b)?s|(1<<t):s,0));
const stats={maximum:{},exactLocal:0,good:0};
for(let s=0;s<(1<<15);s++){
 let used=0,f=0,ok=true;
 for(const m of faces)if((m&s)===m){
  if(m&used){ok=false;break;}used|=m;f++;
 }
 if(!ok)continue;
 if(used===s)stats.exactLocal=Math.max(stats.exactLocal,pop(s&oldmask));
 if(s&~oldmask)continue;
 const l=pop(s),u=pop(s^used),loose=E.filter((_,i)=>(s^used)>>i&1);
 stats.maximum[f]=Math.max(stats.maximum[f]??0,l);
 const inner=loose.some(([a])=>a>=2);
 if(l===9&&f===2&&(!inner||new Set(loose.flat()).size!==6))throw Error("nine-edge block lacks private matching");
 if(l===8&&f===2&&!inner){
  stats.good++;
  for(const [,b] of loose)for(const a of [0,1])
   if(!(s>>E.findIndex(([i,j])=>i===a&&j===b)&1))throw Error("leaf not double attached");
 }else{
  const forced=+(f===2&&(l===9||l===8&&inner));
  const v=u-forced;
  if(6*(12-l)+3*u+9*forced<32+v)throw Error("charge");
 }
}
if(stats.exactLocal!==6||JSON.stringify(stats.maximum)!=='{"0":8,"1":8,"2":9}')throw Error("local maxima");
console.log(JSON.stringify(stats));
```
