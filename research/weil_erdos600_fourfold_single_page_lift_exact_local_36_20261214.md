# The exact fourfold single-page mask: 36 edges, all doubled at optimum

The [threefold local mask](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md) gives 21 over three copies of a unique page. Replace each of the three corners by four independent copies. **The exact maximum is 36 edges if every retained edge has one or two pages.** In fact the upper bound holds even if zero-page edges are allowed. With positive pages, the sole maximizer up to within-fiber relabeling is to retain unequal labels on all three blocks. Every edge of this maximizer has exactly two pages. The equality classification below uses a small exact replay; the upper bound and construction do not.

For any graph \(G\) with exactly one triangle through each edge, putting that mask on every old page gives its categorical product with \(K_4\). It has \(4v(G)\) vertices, \(12e(G)\) edges, and exactly two pages through each edge. Thus in the convention that every edge has at least one page,
\[
F_2(4n)\ \ge\ 12F_1(n).
\]
The 27-line host gives an explicit 108-vertex, 1620-edge, 30-regular graph. In a tensor with \(k\) such factors every edge has exactly \(2^k\) pages, so merely rejecting over-budget edges cannot preserve any part for \(k\ge2\). This strengthens the phenomenon of the [threefold ambient screening barrier](https://github.com/eliottcassidy2000/math/blob/4c1dc7262be41519d52f89ccf34b6b5a3caa285e/research/erdos600_single_page_lift_tensor_ambient_cutoff_20261214.md) on this different template, not the extremal comparison of arbitrary graphs.

## Upper bound from the densest block

Choose the densest pair of fibers, \(B,C\); let it have \(e\) edges. If \(e\le12\), all three blocks sum to at most 36. Otherwise there are at most three missing edges on \(B,C\). For a vertex \(x\) in the remaining fiber, let \(p,q\) be its numbers of neighbors in \(B,C\). The \(B,C\)-rectangle on those neighbors has maximum degree two, because each of its degrees counts the pages through an edge incident to \(x\). It therefore needs at least
\[
pq-2\min(p,q)
\]
missing edges. In the table we use this inequality only for \(p+q\ge5\) (so \(1\le p,q\le4\)).

- For \(e=15,16\), fewer than two missing edges in the block force \(p+q\le4\), total at most 32.
- For \(e=14\), two missing edges force \(p+q\le5\), total at most 34.
- For \(e=13\), three missing edges force \(p+q\le6\). Equality needs \(p=q=3\), and all three missing edges in that rectangle form a perfect matching, since every row and column needs a missing entry. Consequently at most one pair of neighbor sets gives degree six: it must use exactly the endpoints of the three globally missing edges. That row pattern can occur at most twice since it shares six pages with each copy on the \(B,C\) block. The total is at most \(13+2\cdot6+2\cdot5=35\).

For existence label copies \(0,1,2,3\) and prohibit equal indices in every block. A retained edge has two endpoints with distinct labels, leaving precisely the other two labels for the third corner.

## Exact equality replay, with the positive-page rule

At equality each block has 12 edges, and each vertex in the remaining fiber has degree six: any row of degree seven needs at least six missing entries, while the whole block has four. A row is determined by its two bitmasks of neighbors. Its page mask is the intersection of their rectangle with the \(B,C\) edges. At each selected neighbor the page degree must be one or two, and over the four rows each \(B,C\) edge must occur once or twice. This leaves just 24 records \((B\!C,\{\text{four row-pairs}\})\); their \(B,C\) omissions range over all 24 perfect matchings, and the row-pairs are then determined. Undoing the suppression of the four row labels gives \(24\cdot24=576\) masks for fixed named fibers. The following verification is self-contained.

```js
const pc=new Uint8Array(65536);
for(let i=1;i<65536;i++) pc[i]=pc[i>>1]+(i&1);
let count=0;
for(let mask=0;mask<65536;mask++) {
  if(pc[mask]!==12) continue;
  const rows=[];
  for(let s=1;s<16;s++) for(let t=1;t<16;t++){
    if(pc[s]+pc[t]!==6) continue;
    let page=0, ok=true;
    for(let i=0;i<4;i++) if(s>>i&1) {
      const x=(mask>>(4*i)&15)&t;
      if(pc[x]<1||pc[x]>2) ok=false;
      page|=x<<(4*i);
    }
    for(let i=0;i<4;i++) if(t>>i&1) {
      const x=pc[page&(0x1111<<i)];
      if(x<1||x>2) ok=false;
    }
    if(ok) rows.push({s,t,page});
  }
  const picked=[];
  function search(lo,once,twice,L,R){
    if(picked.length===4){
      if(once!==mask||L!==12||R!==12) return;
      count++;
      const omitted=65535^mask;
      for(let i=0;i<4;i++){
        if(pc[omitted>>(4*i)&15]!==1 || pc[omitted&(0x1111<<i)]!==1)
          throw Error("not the complement of a matching");
      }
      if(new Set(picked.map(x=>x.s)).size!==4) throw Error("repeated row");
      for(const {s,t} of picked){
        const i=31-Math.clz32(15^s);
        if(((omitted>>(4*i))&15)!==(15^t)) throw Error("row mismatch");
      }
      return;
    }
    for(let i=lo;i<rows.length;i++){
      const x=rows[i];
      if(twice&x.page) continue;
      picked.push(x);
      search(i,once|x.page,twice|(once&x.page),L+pc[x.s],R+pc[x.t]);
      picked.pop();
    }
  }
  search(0,0,0,0,0);
}
if(count!==24) throw Error("wrong named-block census");
```

## The first non-completable positive-page mask is two edges below optimum

Independently of the [analytic optimum classification](https://github.com/eliottcassidy2000/math/blob/422b14b35bff1732fb857782b1f8b9ba5a1c1f0d/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md), ask whether a legal near-optimum can be embedded into an aligned crown by adding edges only. **All 35-edge masks can; 34 edges is the first failure.** Every non-completable 34-edge mask is a relabeling, allowing fiber permutation, of the following one. Use binary masks with least significant bit labeling index 0. The B–C block has decimal mask 31710, read in four rows of four bits, and the A rows have (B-neighbors,C-neighbors)

    (7,7), (11,11), (12,13), (13,12).

Its blocks are (11,11,12); it has 20 triangles, eight single-page edges, and 26 double-page edges. The last two A rows have the same only available completion label: they omit, respectively, {0,1} in B and {1} in C, then {1} in B and {0,1} in C. After aligning the B,C missing matching this is the same one-label Hall obstruction (the displayed B–C missing matching is the identity); hence no crown completion contains it. It is one outside edge from a crown, with three other crown edges absent.

Here is a replay of all masks with at least 33 edges, picking a largest block as B–C and suppressing the A-row labels. Results by edge count, total records and crown-completable records, are (33, 68208, 45312), (34, 5184, 4896), (35, 576, 576), (36, 24, 24). A putative completion is exactly an omitted perfect matching between B and C, together with a permutation of the four compatible labels for A. Every bad 34-edge record has a unique largest block and four distinct A rows. With that largest block pinned there are 288 such records, or 6912 with all rows labeled. The example has an orbit of size 6912 under independent permutations of the three fibers, so accounts for all of them (and letting the largest block vary just permutes fibers). This is a local edit result: it does not say how to repair an unrestricted #600 extremizer.

```js
function solve(goal){
const P=new Uint8Array(65536);for(let i=1;i<P.length;i++)P[i]=P[i>>1]+(i&1);
const rect=[];for(let s=0;s<16;s++)for(let t=0;t<16;t++){
 if((s===0)!=(t===0))continue;
 let u=0;for(let i=0;i<4;i++)if(s>>i&1)u|=t<<(i*4);
 rect.push({s,t,u,d:P[s]+P[t]});
}
rect.sort((a,b)=>b.d-a.d);
const columns=[0x1111,0x2222,0x4444,0x8888];
let tested=0,nodes=0;const hits={};const bad={};const sizes={}; const good={}; const perms=[];function per(x){if(x.length===4){perms.push(x);return}for(let i=0;i<4;i++)if(!x.includes(i))per([...x,i])}per([]);
for(let B=0;B<65536;B++){
 const w=P[B];if(3*w<goal)continue;
 const row=rect.filter(({s,t,u})=>{const p=u&B; for(let i=0;i<4;i++){
  if((s>>i&1)&&!(P[p>>>(4*i)&15]>=1&&P[p>>>(4*i)&15]<=2))return false;
  if((t>>i&1)&&!(P[p&columns[i]]>=1&&P[p&columns[i]]<=2))return false}return true;}).map(x=>({...x,p:x.u&B}));
 if(w+4*row[0].d<goal)continue;
 tested++;
 const chosen=[];
 function rec(i,lower,seen,dups,l,r){
   nodes++;const left=4-i;
   if(w+l+r+left*row[lower].d<goal||P[B^seen]>left*8)return;
   if(!left){
      if(seen!==B||l>w||r>w||w+l+r<goal)return;
      const E=w+l+r;sizes[E]=(sizes[E]||0)+1; const emb=perms.some(p=>p.every((j,i)=>!(B&(1<<(4*i+j))))&&perms.some(a=>a.every((i,x)=>!(chosen[x].s>>i&1)&&!(chosen[x].t>>p[i]&1))));if(emb)good[E]=(good[E]||0)+1;else bad[E]??={B,chosen:chosen.map(({s,t})=>[s,t])};let p=[w,l,r].sort((a,b)=>a-b).join(",");
      const num2=P[dups]+chosen.reduce((z,o)=>z+2*P[o.p]-o.d,0);
      let key=p+"/"+num2;hits[key]??={B,chosen:chosen.map(({s,t})=>[s,t]),count:0};
      hits[key].count++;return;
   }
   for(let j=lower;j<row.length;j++){
      const o=row[j];if(w+l+r+left*o.d<goal)break;
      if((dups&o.p)||l+P[o.s]>w||r+P[o.t]>w)continue;
      chosen.push(o);rec(i+1,j,seen|o.p,dups|(seen&o.p),l+P[o.s],r+P[o.t]);chosen.pop();
   }
 }
 rec(0,0,0,0,0,0);
}
return{tested,nodes,sizes,good,bad};}
const z=solve(33); console.log(z);
```

## Consequence for the ambient tensor screen

At 35 or 36 edges, every triangle has at least two double-page edges. For 36 this is immediate. For 35 use the completion result: a single edge deletion can remove pages from at most one edge of any surviving triangle. Indeed the deleted edge has two old pages, whose third vertices lie in the same fiber. If two affected edges come from the same removed triangle they determine that triangle, not a surviving one; if they come from distinct removed triangles, they involve both of those third vertices and cannot lie together in a tripartite triangle.

At 34 the threshold drops to one double-page edge in some triangle. In the crown, take an A-vertex whose missing label is 0, and delete its edges to B-label 3 and C-label 3. Neither deleted edge was on a triangle with the other: B-label 3 and C-label 3 are nonadjacent. Their lost pages also reduce disjoint sets of retained edges, so no zero-page edge is created. The two surviving triangles at that A-vertex whose B,C labels are 1,2 in either order have two single-page edges incident to A and one doubled edge in B–C. Thus three copies of this local mask already permit a triangle after the cap-two ambient screen: choose the unique doubled side on a different projected edge in each copy. This is a surviving triangle, not an edge-density improvement after screening away every zero-page edge.
