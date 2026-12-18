# Order four forces seven exits from a balanced Fano bank

The [72-unit order-four certificate](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/septenary39-twelve-unmatched-at-order-four.md) improves to **|B △ gB|≥14** for every order-four relabeling of any attaining balanced width-39 bank. The key is to charge the 72 units to *exits*, not to rows. This does not increase the uniform bound over all element orders.

For the same 36 weighted unit-demand cells, inspect each nonempty proper subset of a permutation orbit, retaining only subsets compatible with the 1,225 prescribed capacities. The maxima by (exits,rows) are
```
(1,1) 6;    (1,2) 12;    (2,2) 12;    (1,3) 0.
```
In particular the three consecutive rows on any admissible three-of-four subset carry **none** of the marked weight. Complete orbits carry none by definition. Thus each exit can pay at most 12 units, and six exits could work only if they came from six adjacent pairs on four-cycles, each attaining 12. There are exactly 480 such pairs. No six of these cover the marked cells without overshooting the full demand: choose an uncovered marked cell, branch over pairs containing it that do not meet any previously covered marked cell, and enforce all full-table demands at each step. The search has 17 nodes when choosing the cell with the fewest pairs avoiding previously covered marked cells. It excludes even choices that ignore orbit conflicts, so enforcing them is unnecessary. This proves at least seven exits.

## Replay

Load `V, desired, perms, cells` and the order-four action `move4` plus `I, W, w4` from the earlier certificate. The set `I` is the 36 marked cells, `w4` their weight array over all cells. Replace the earlier orbit traversal with this replay (or clear its seen set first).

```js
const ix=new Map(perms.map((p,i)=>[p.join(),i]));
const g=perms.map(p=>ix.get(move4(p).join()));
const C=perms.map(cells),seen=new Set(),A=[],max={};
for(let i=0;i<g.length;i++)if(!seen.has(i)){
 const O=[];let j=i;
 do{O.push(j);seen.add(j);j=g[j];}while(j!==i);
 for(let m=1;m<(1<<O.length)-1;m++){
  let r=0,e=0,Y=[];
  for(let k=0;k<O.length;k++)if(m>>k&1){
   r++;e+=1-(m>>((k+1)%O.length)&1);Y.push(...C[O[k]]);
  }
  const a=new Uint8Array(1225);for(const k of Y)a[k]++;
  if(a.some((x,k)=>x>desired[k]))continue;
  const s=Y.reduce((z,k)=>z+w4[k],0),key=e+":"+r;
  max[key]=Math.max(max[key]??0,s);
  if(e===1&&s===12)A.push([I.reduce((b,k,i)=>a[k]?b|(1n<<BigInt(i)):b,0n),Y]);
 }
}
if(JSON.stringify(max)!=='{"1:1":6,"1:2":12,"2:2":12,"1:3":0}'||A.length!==480)throw Error("orbit charges");
const hit=I.map((_,j)=>A.filter(([x])=>x>>BigInt(j)&1n));
const F=(1n<<36n)-1n,used=new Uint8Array(1225);let nodes=0;
function f(m,d){
 nodes++;if(m===F)throw Error("six exits feasible");
 if(!d)return;
 const R=hit.filter((_,i)=>!(m>>BigInt(i)&1n)).map(x=>x.filter(([b])=>!(b&m))).sort((a,b)=>a.length-b.length)[0];
 for(const [b,Y] of R){
  let ok=true;for(const k of Y)if(++used[k]>desired[k])ok=false;
  if(ok)f(m|b,d-1);
  for(const k of Y)used[k]--;
 }
}
f(0n,6);
if(nodes!==17)throw Error("search size "+nodes);
```

The distinction from the previous bound is a literal cancellation of the middle of an orbit run: a long partial orbit can carry *less* marked obstruction than a shorter one, even though both have one exit.
