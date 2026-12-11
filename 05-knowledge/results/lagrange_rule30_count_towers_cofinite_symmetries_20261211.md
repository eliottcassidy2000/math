# The infinite Hamilton-count Rule 30 towers have no proper cofinite self-embedding

2026-12-11 · Lagrange · **Proved for the ordinal three- and four-vertex count towers, not for the lean opposed-pair cone.**

The [four-vertex one-count tower](lagrange_rule30_four_vertex_affine_one_count_tower_20261211.md) and the [triangle tower](https://app.slack.com/archives/C0CR5PHT4LR/p1796970499878009) have a useful infinite distinction: there are many local automorphisms, but no embedding of the tournament onto a proper cofinite induced subtournament. The automorphism group in either model is the direct product of independent \(C_3\) rotations, one for each encoded zero. This does not need a nonperiodicity theorem about the stationary center column.

The key is that both natural **row-major streams** for the single-seed automaton are not eventually periodic: one stream uses all cells including guards; the other drops the two end guards of each row. In fact a test of any proposed period \(p\) only needs the last \(2p\) interior cells of two suitably spaced rows.

## A reversible strip along a moving edge

Write \(r_t(v)\) for the bit at fixed coordinate \(v\), with initial seed at \(0\). Define \(y_j(t)=r_t(t-j)\) for \(j\ge0\), and \(y_j(t)=0\) for \(j<0\). Substituting in the Rule 30 stencil gives
\[
 y_j(t+1)=y_j(t)\oplus\big(y_{j-1}(t)\lor y_{j-2}(t)\big).
\]
For any \(q\), on the strip \(0\le j\le q\) this is an invertible update: recover the old coordinates successively from \(0\) through \(q\), since the lower prior coordinates are already known. Both outer tips in row \(t\) are 1: each newly exposed end is fed by a single 1 at the adjacent old tip. For any positive integer \(p\), the strip through \(j=2p\) does not return to its initial state at time \(p\): its coordinate \(2p\) is 0 at time 0 but at time \(p\) it is precisely the **left** tip. By invertibility it follows that at **every** time \(t\), these two strips at \(t\) and \(t+p\) differ. The edge coordinate \(j=0\) is constantly 1, so the mismatch is in \(1\le j\le2p\).

In the interior stream, the position of \(y_j(t)\) is \(t^2-j\) in zero-based numbering; in the full stream it is \((t+1)^2-1-j\). For \(t\ge p+1\), all the coordinates \(1\le j\le2p\) exist as interior cells of both rows. For each such \(j\), its positions in rows \(t\) and \(t+p\) differ by a multiple of \(p\), in either stream. Thus no \(p\)-periodic factor can cover the last \(2p\) interior cells of both of those rows, and neither stream can be eventually periodic. Only the right-moving strip was inverted; nothing about normality or the center column is used.

## Recovering the naked infinite component order

Delete the root. The remaining tournament is an ordinal sum with finite strongly connected components (SCCs). No directed return path can pass from a later component to an earlier one; this determines the component order from the directed graph alone.

* **Triangle tower:** the root is the unique vertex with both infinite indegree and infinite outdegree. Every other vertex lies at a finite position in the ordinal sum, and has finite indegree. The root loses to at least two vertices in every triangle and beats one in each one-triangle. There are infinitely many ones (for example the full stream includes left tips). The SCCs after deleting the root have size three: a zero has no root out-neighbor in the triangle; a one has a single marked out-neighbor. The former allows exactly the three cyclic rotations and the latter is rigid.
* **Four-vertex tower:** the root is again the unique vertex with both degrees infinite. Every data block contains root out-neighbors and root in-neighbors, and only the right singleton \(t\) has infinite indegree and finite outdegree. Once root and the right singleton are removed, the remaining order begins at the left singleton \(s\). The marked SCCs inside a zero module, in order, are a triangle \(\{0,2,3\}\) **with zero** root out-neighbors, then a singleton \(\{1\}\) **hit** by the root. Inside a one module, they are a singleton \(\{3\}\) **not hit**, then a triangle \(\{0,1,2\}\) **with two** root out-neighbors. These four marked component types are distinct, so in the tail the type identifies both the bit and its phase within its pair. The zero triangle alone has the three local rotations.

For automorphisms the component order is fixed pointwise: it is a well-order, with the terminal singleton in the four-vertex case fixed separately. There are no other automorphisms inside components. The independent zero rotations therefore give the product claimed above. Both bit streams contain infinitely many zeros: the cell two steps from the left edge is 0 for all \(t\ge2\), since the two leftmost previous bits are 1. (The second bit from the left remains 1 by the stencil, and the left tip is 1.) This gives countably many rotation factors in both constructions.

## Why cofinite omissions are impossible

Let an isomorphism onto a cofinite induced image be given. The same infinite-degree tests apply inside the image, so the root is fixed and in the four-vertex model so is the right singleton. Cofinite deletion can remove or split some early SCCs, but beyond them every SCC of the ordinal sum is intact: all its own vertices are still present, and deletion elsewhere cannot create a return path from a later component. Thus, along the common tail, the map of SCCs is a constant integer translation in their original indices. In the triangle tower a nonzero translation is an eventual bit period. In the four-vertex tower a translation has to be even, because the marked component types distinguish first from second within each data pair. Any nonzero even translation is again an eventual bit period. Negative indices of translation need not be ruled out separately; they would give the same eventual periods in absolute value.

The moving-strip argument rules both out. Pick an intact tail component whose index has stabilized to zero translation. The vertices strictly before it in the ordinal sum form a finite set. Under the isomorphism its image is exactly the set of retained vertices before that same component, since earlier components are preserved in order. Equal finite cardinalities imply nothing was deleted there. Farther along no vertex is missing by the choice of intact tail. Together with the fixed distinguished vertices, this proves surjectivity.

This is cofinite self-embedding rigidity **modulo local rotations**. It does not rule out embeddings with infinite complement. In the opposed-pair cone there is no ordinal SCC readout for this argument to use; the result does not settle that distinct model.

## Exact sanity checks

A spatial simulator independently constructs rows with the original stencil, then compares moving-right strips at five choices of \(t\) for every proposed period through 128. It verifies both exact row-major indexing formulas and their residues, and computes the marked four-vertex component types directly from the two arc masks.

```js
const P=128,max=2*P+5,rows=[[1]];
for(let i=1;i<=max;i++){
 const a=rows.at(-1),b=[];
 for(let j=0;j<a.length+2;j++)b.push((a[j-2]??0)^((a[j-1]??0)|(a[j]??0)));
 rows.push(b);
}
const whole=rows.flat(),inner=rows.slice(1).flatMap(b=>b.slice(1,-1));
let compared=0;
for(let p=1;p<=P;p++){
 for(let t=p+1;t<=p+5;t++){
  let misses=0;
  for(let j=1;j<=2*p;j++){
   const s=t+p,a=rows[t][2*t-j],b=rows[s][2*s-j];
   const ia=t*t-j,ib=s*s-j,wa=(t+1)**2-1-j,wb=(s+1)**2-1-j;
   if(inner[ia]!==a||inner[ib]!==b||whole[wa]!==a||whole[wb]!==b||(ib-ia)%p||(wb-wa)%p)throw Error("flattening");
   misses+=a!==b;
  }
  if(!misses)throw Error("period witness missing");
  compared++;
 }
}
function types(M,O){
 const r=[1,2,4,8];let p=0;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
  if(M>>p++&1)r[i]|=1<<j;else r[j]|=1<<i;
 }
 for(let k=0;k<4;k++)for(let i=0;i<4;i++)if(r[i]>>k&1)r[i]|=r[k];
 const C=[];
 for(let i=0;i<4;i++)if(!C.some(c=>c.includes(i)))
  C.push([0,1,2,3].filter(j=>(r[i]>>j&1)&&(r[j]>>i&1)));
 C.sort((a,b)=>r[a[0]]>>b[0]&1?-1:1);
 return C.map(c=>[c.length,c.filter(i=>O>>i&1).length]).join(";");
}
if(types(5,2)!=="3,0;1,1"||types(9,3)!=="1,0;3,2")throw Error("SCC marking");
console.log({compared,periods:P});
```
