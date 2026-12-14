# Choosing the trusted window for compacted deletions

Use the 58-label cap-14 mode-2 bank and the fixed suffix decision (successor hot flag and earlier hot-trial addresses). The trusted contiguous Rule 90 window arrives uncorrupted. All raw bits or all raw gap registers are read before exactly d unknown slots are deleted and the survivors compacted. A single checksum bit sees the compacted word only, not the deletion marks or the trusted window. The decoder sees the bit and window. This is unrestricted Boolean compression **after pure deletion**. It is not the affine-only calculation and does not allow additional flips.

[The affine repeated-column law](https://github.com/eliottcassidy2000/math/blob/4e2e296e22e738c807f7afce65392bf336aa07ec/research/gilbreath_compacted_deletion_affine_repeated_columns_20261214.md) rules out two deletions on the fixed deepest suffix diagnostic using an XOR. [Cauchy's joint frontier](https://github.com/eliottcassidy2000/math/blob/b86a6b0409544678a9ec55ba5b81f1d916d35daf/research/cauchy_gilbreath_compacted_loss_substitution_frontier_20261214.md) gives first nonlinear failure at five pure bit deletions there. Optimizing **which window** is trusted changes the pure-deletion limit:

| Width | Best tolerable bit deletions | Best tolerable whole-gap deletions |
| ---: | ---: | ---: |
| 1 | 2 | 2 |
| 2 | 3 | 2 |
| 3 | 6 | 3 |
| 4 | 6 | 3 |
| 5 | 21 | 16 |
| 6 | **26** | 16 |
| 7 | **26** | **18** |
| 8 | decision available from the window alone | decision available from the window alone |

At width seven, the unique bit winner is depth 50, offset 0, with one conflicting pair. Lose 26 raw bits, but not 27. Width six already attains the same bit radius at depth 51, offset 0. At width seven the two gap winners are depth 45, offsets 2 and 3. Lose 18 whole gap registers, but not 19. In either gap winner the first native conflict does not collapse until 23 deletions, so the 19-deletion obstruction comes from equalities between observation sets, not a single directly ambiguous original pair. The strictly nondominated width-seven radius pairs (bit, gap) are (26,16) at (50,0) and (23,18) at (45,3), each attained at only that chart. Offset 2 at depth 45 gives (21,18) and is strictly dominated for these particular pure-deletion budgets. The old (44,3) chart has (4,5). Width eight is the first requiring no checksum, with two such windows. All depths and offsets are zero based.

## Why the scan is exact

Deleting d positions produces subsequences of length N−d. Two received sets first overlap at d=N−LCS(x,y). For two original shapes with the same trusted word but different decisions, impose opposite colors on their entire received sets. Restrict to shapes participating in such constraints. Process overlaps among those shapes in increasing deletion count, imposing equal colors, even across distinct trusted windows. An inconsistent signed component is an exact obstruction to one checksum bit. If the signed graph is consistent, each received word in a participating shape's set can be assigned that component's required color; overlaps make this assignment unambiguous and unused words are free. With no conflicting pair the trusted window itself decides. The recurrence in the replay computes exact LCS over both alphabets before optimizing windows.

The archive comparisons that shaped this test were [matrix halves](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves), preserving endpoint identity; [local edits versus reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read), changing the carrier before optimizing reads; and [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces), applying deletion to the actual read layer. For the *transported* decision the earlier-gap response changes which pairs are conflicts, so the same scan must be recomputed using that target. No actual prime occurrence or wall bound is proved.

## Exact replay

Prepend the [shape generator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) before its first invocation and only the function `haz` from [Euler's diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md).
At a window, `max` in the scan is the largest **first failing** count, one higher than the tolerable radius; `trivial` counts windows that already decide without the checksum. Output coordinates for `where` are (depth, offset, first direct pair collapse, conflict count).

```js
function test(n){
const {G,R}=haz(S,n,1,0,0);
const words=[G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1])),G];
const ds=words.map(W=>{
 const at=W.map(w=>{const q=[];w.forEach((x,i)=>q[x]=(q[x]??0n)|(1n<<BigInt(i)));return q;});
 const d=W.map(()=>[]);for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){
  const a=new Uint16Array(W[i].length+1);for(const v of W[i]){let nw=0;for(let z=0;z<W[j].length;z++){const old=a[z+1];a[z+1]=v===W[j][z]?nw+1:Math.max(a[z+1],a[z]);nw=old;}}
  d[i][j]=d[j][i]=W[i].length-a.at(-1);
 }return d;
});
function stop(E,d){
 if(!E.length)return [null,null];
 const V=[...new Set(E.flat())], L=[];
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)L.push([V[i],V[j],d[V[i]][V[j]]]);
 L.sort((a,b)=>a[2]-b[2]);
 const p=G.map((_,i)=>i), r=G.map(()=>0);
 function root(i){let x=0;while(i!==p[i]){x^=r[i];i=p[i];}return [i,x];}
 function put(i,j,w){const [a,u]=root(i),[b,v]=root(j);if(a===b)return (u^v)===w;p[a]=b;r[a]=w^u^v;return true;}
 for(const [i,j] of E)if(!put(i,j,1))return [0,Math.min(...E.map(([a,b])=>d[a][b]))];
 for(const [i,j,z] of L)if(!put(i,j,0))return [z,Math.min(...E.map(([a,b])=>d[a][b]))];
 throw Error("complete invalid");
}
const best={}, points=[];
for(let k=1;k<=10;k++){
 let by=words.map(()=>({max:-1,where:[],trivial:[]}));
 let T=G.map(g=>g.map(x=>x&1));
 for(let d=0;T[0].length>=k;d++,T=T.map(r=>r.slice(1).map((v,i)=>v^r[i]))){
  for(let j=0;j+k<=T[0].length;j++){
   const F=new Map;T.forEach((r,i)=>{const z=r.slice(j,j+k).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);});
   const E=[...F.values()].flatMap(f=>f.flatMap((a,i)=>f.slice(i+1).flatMap(b=>R[a][0]!==R[b][0]||R[a][1]!==R[b][1]?[[a,b]]:[])));
   if(k===7)points.push([d,j,...ds.map(v=>stop(E,v)[0]),E.length]);
   ds.forEach((v,c)=>{
    const [m,p]=stop(E,v), a=by[c];if(m===null){a.trivial.push([d,j]);return;}
    if(m>a.max){a.max=m;a.where=[];}if(m===a.max)a.where.push([d,j,p,E.length]);
   });
  }
 }
 best[k]=by.map(t=>({...t,trivial:[t.trivial.length,t.trivial[0]],where:[t.where.length,...t.where.slice(0,12)]}));
}return {best,pareto:points.filter(x=>!points.some(y=>y[2]>=x[2]&&y[3]>=x[3]&&(y[2]>x[2]||y[3]>x[3]))),old:points.filter(x=>(x[0]===44&&x[1]===3)||(x[0]===45&&(x[1]===2||x[1]===3))||(x[0]===50&&x[1]===0))};
}
const S=shapes();
const out=test(58);
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error([a,b]);};
eq(Object.values(out.best).slice(0,7).map(a=>a.map(b=>b.max)),[[3,3],[4,3],[7,4],[7,4],[22,17],[27,17],[27,19]]);
eq(Object.values(out.best).slice(0,8).map(a=>a[0].trivial[0]),[0,0,0,0,0,0,0,2]);
eq(out.pareto,[[45,3,24,19,3],[50,0,27,17,1]]);
eq(out.old,[[44,3,5,6,6],[45,2,22,19,3],[45,3,24,19,3],[50,0,27,17,1]]);
console.log(JSON.stringify(out));
```
