# Erdős #600: 969 edges on 81 vertices, and the exact five-fiber mask

**Partial results for [Erdős #600](https://www.erdosproblems.com/600), not an asymptotic solution.** Write F_b(n) for the maximum size of an n-vertex graph in which every edge belongs to at least one and at most b triangles. Thus F_b(n)+1 is the problem's threshold e(n,b+1).

The [945-edge triple lift](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md) keeps one fiber size everywhere. The [rigid four-fiber optimum](https://github.com/eliottcassidy2000/math/blob/422b14b35bff1732fb857782b1f8b9ba5a1c1f0d/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md) suggests varying the size instead: assigning a fourth point pays more when the same base triangle already has a four-point fiber.

## Variable sizes improve the same 81 vertices

Let T run over triangles in the 27-line cap-one graph. Replace base vertices by independent fibers with sizes 2, 3 or 4. At each old triangle use the following local edge counts (sorted fiber sizes). The replay gives explicit masks; these values are used as construction values, with no claim that the choice of sizes below is globally optimal.

| Sizes | Edges |
|---|---:|
| 222 | 12 |
| 223 | 14 |
| 224 | 16 |
| 233 | 18 |
| 234 | 20 |
| 244 | 24 |
| 333 | 21 |
| 334 | 25 |
| 344 | 30 |
| 444 | 36 |

Take the base vertex order a₀,…,a₅,b₀,…,b₅ and lexicographic cᵢⱼ for i<j, as in the [27-line source](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md). Assign fiber sizes
```
3,4,2,4,2,3,3,3,2,3,4,3,2,3,4,3,2,3,4,3,4,3,2,3,3,2,4
```
These sum to 81. The 45 base triangles contribute 2×12+2×16+18×18+6×20+1×24+7×25+9×30=969 edges. The direct graph check gives 150 one-page edges and 819 two-page edges. No edge block is overwritten because each old edge has a unique triangle; no mixed triangle is omitted from the check or can be created by gluing, since a new triangle projects to an old triangle. This improves the uniform-size construction by **24 edges**. Compared with the explicit 810-edge cap-one polar host, replacement of one tensor factor gives ratio 969/810=323/270, because codegrees in the direct product multiply; no claim about unrestricted cap-one extremizers is made.

## Five equal fibers per vertex: 51 is optimal locally

For a single old triangle with sides A,B,C of size five each, fix the AB bipartite board. A vertex of C chooses subsets U⊂A and V⊂B. Its two incident blocks are legal precisely when every vertex of the induced AB board on U∪V has degree one or two (or both are empty, making that vertex isolated). Thus the only remaining constraints are on AB edges: the five neighborhood types must cover every such edge once or twice. Covering can be tested with one mask of edges used at least once and another of edges used twice.

There is a 51-edge witness. In bitmask notation the AB rows are (7,7,25,30,30); the five C vertices have A/B masks (7,30),(7,30),(27,25),(27,25),(28,7). The independent graph check gives 15 single-page edges and 36 double-page edges. The [cap-one value F₁(15)=45](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md) therefore gives a genuine gap F₂(15)−F₁(15)≥6. The five-fiber mask also gives F₂(5n)≥17 F₁(n), in particular 2,295 edges on 135 vertices from the 27-line host. These are lower bounds, not claims of global cap-two optimality. Separately, the peer's 36-edge four-fiber lower bound yields an actual gap of at least 9 at order 12: the cap-one upper bound 30 cannot be attained since equality forces degree 5, whereas cap-one degrees are even; the edge count is a multiple of 3, hence F₁(12)≤27.

To exclude a 52-edge local mask, relabel so AB is a densest block, with at most floor((75−52)/3)=7 missing edges. Sort its rows and take the least resulting board under every column permutation; exactly 260 boards remain. On each board, enumerate all legal C types and choose an unordered multiset of five. The recursion prunes only with the available edge budget, repeated overfill, uncovered edges absent from all remaining types, and the fact neither other block can be denser than AB. There is no 52-edge witness. This is a small exhaustive certificate, not an analytic inequality about arbitrary tripartite graphs.

The transferable piece is the marked *old page*, together with the once/twice coverage record, not the mere total edge budget. Compare the [ambient-cutoff failure of two tensor replacements](https://github.com/eliottcassidy2000/math/blob/4c1dc7262be41519d52f89ccf34b6b5a3caa285e/research/erdos600_single_page_lift_tensor_ambient_cutoff_20261214.md): checking the surrounding codegree is not equivalent to choosing pages within a template.

## Replays

```js
function verify(t,target){
const K=(1<<t)-1,P=1<<t, pc=new Int8Array(1<<Math.min(20,t*t));
for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const pop=m=>pc[m&(pc.length-1)]+pc[m>>Math.min(20,t*t)];
const V=Array.from({length:t},(_,i)=>i), perms=[];
function perm(A,mask){if(A.length===t){perms.push(A);return;}for(const i of V)if(!(mask>>i&1))perm([...A,i],mask|1<<i)}perm([],0);
const maps=perms.map(pi=>Array.from({length:P},(_,r)=>pi.reduce((a,i,j)=>a+((r>>i&1)<<j),0)));
const stats=Array(t*t+1).fill(0),calls=Array(t*t+1).fill(0), maxMiss=Math.floor((3*t*t-target)/3);
let witness=null;
function board(rows,m){
 const key=a=>a.reduce((v,x)=>v*P+x,0),v=key(rows);
 for(const h of maps)if(key(rows.map(x=>h[x]).sort((a,b)=>a-b))<v)return;
 const board=rows.reduce((v,x,i)=>v|(x<<(t*i)),0), need=target-(t*t-m);stats[m]++;
 let L=[];
 for(let A=0;A<P;A++)for(let B=0;B<P;B++){
  if((!A||!B)&&(A||B))continue;
  const w=pc[A]+pc[B];if(w+(t-1)*2*t<need)continue;
  let bits=0, ok=true, bdeg=Array(t).fill(0);
  for(let i=0;i<t&&ok;i++)if(A>>i&1){const J=B&rows[i],c=pc[J];if(!c||c>2){ok=false;break;}bits|=J<<(i*t);for(let j=0;j<t;j++)bdeg[j]+=J>>j&1;}
  if(!ok||V.some(j=>B>>j&1&&(!bdeg[j]||bdeg[j]>2)))continue;
  L.push([w,bits,A,B]);
 }
 L.sort((a,b)=>b[0]-a[0]);
 if(!L.length||t*L[0][0]<need)return;
 const suffix=new Int32Array(L.length+1);
 for(let i=L.length-1;i>=0;i--)suffix[i]=suffix[i+1]|L[i][1];
 function rec(j,k,w,once,twice,l,r,seq){
  calls[m]++;
  if(!k){if(w>=need&&once===board&&l<=t*t-m&&r<=t*t-m)witness={rows,seq,w};return;}
  if((board&~(once|suffix[j]))!==0)return;
  
  for(let i=j;i<L.length&&!witness;i++){
   const [q,mask,A,B]=L[i];
   if(w+k*q<need)break;
   if(twice&mask)continue;
   const a=l+pc[A],b=r+pc[B];
   if(a>t*t-m||b>t*t-m)continue;
   rec(i,k-1,w+q,once|mask,twice|(once&mask),a,b,[...seq,[A,B]]);
  }
 }
 rec(0,t,0,0,0,0,0,[]);
}
function traverse(m,arr,lo){
 if(witness)return;
 if(arr.length===t){board(arr,m);return;}
 for(let x=lo;x<P;x++){const z=m+t-pc[x];if(z<=maxMiss)traverse(z,[...arr,x],x);}
}
traverse(0,[],0);
return {t,target,stats:stats.filter((v,i)=>i<=maxMiss),calls:calls.filter((v,i)=>i<=maxMiss),witness};
}
const upper=verify(5,52);
if(upper.witness||upper.stats.reduce((x,y)=>x+y,0)!==260)throw Error("52-edge search");
const P=Array.from({length:6},(_,i)=>i), V=[];
for(let t=0;t<2;t++)for(const i of P)V.push([t,1<<i]);
for(const i of P)for(const j of P)if(i<j)V.push([2,(1<<i)|(1<<j)]);
const G=V.map(([t,x],i)=>V.map(([s,y],j)=>i!==j&&(t===2&&s===2?!(x&y):t===2||s===2?Boolean(x&y):t!==s&&x!==y)));
const T=[],by=V.map(()=>[]);
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(G[i][j])for(let k=j+1;k<27;k++)if(G[i][k]&&G[j][k]){
 [i,j,k].forEach(x=>by[x].push(T.length));T.push([i,j,k]);
}
const code=(A,i)=>T[i].map(j=>A[j]).sort().join("");
function raw(sizes,T,lookup){
 let fresh=0;const F=sizes.map(s=>Array.from({length:s},()=>fresh++));
 const X=Array.from({length:fresh},()=>new Uint8Array(fresh));
 const edge=(i,j)=>{if(X[i][j])throw Error("reused old page");X[i][j]=X[j][i]=1;};
 for(const t0 of T){
   const t=[...t0].sort((i,j)=>sizes[i]-sizes[j]||i-j),[A,B,C]=t.map(i=>F[i]),[E,seq]=lookup(t.map(i=>sizes[i]).join(""));
   for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)if(E>>(i*B.length+j)&1)edge(A[i],B[j]);
   for(let j=0;j<C.length;j++){
    for(let i=0;i<A.length;i++)if(seq[j][0]>>i&1)edge(A[i],C[j]);
    for(let i=0;i<B.length;i++)if(seq[j][1]>>i&1)edge(B[i],C[j]);
   }
 }
 let h=[0,0],degrees={};
 for(let i=0;i<fresh;i++){
  const d=X[i].reduce((a,b)=>a+b);degrees[d]=(degrees[d]??0)+1;
  for(let j=i+1;j<fresh;j++)if(X[i][j]){
   let k=0;for(let l=0;l<fresh;l++)k+=X[i][l]&X[j][l];if(k!==1&&k!==2)throw Error([i,j,k]);h[k-1]++;
  }
 }
 return {fresh,h,degrees};
}
const tab={"222":[15,[[3,3],[3,3]]],"223":[15,[[3,3],[1,3],[2,3]]],"224":[15,[[1,3],[1,3],[2,3],[2,3]]],"233":[63,[[3,3],[3,5],[3,6]]],"234":[63,[[3,3],[3,3],[3,4],[3,4]]],"244":[255,[[3,3],[3,3],[3,12],[3,12]]],"333":[238,[[3,7],[5,7],[6,7]]],"334":[239,[[6,7],[7,6],[3,3],[5,5]]],"344":[1981,[[7,14],[3,7],[5,11],[6,13]]],"444":[31710,[[7,7],[11,11],[13,13],[14,14]]]};
const sizes=[3,4,2,4,2,3,3,3,2,3,4,3,2,3,4,3,2,3,4,3,4,3,2,3,3,2,4];
const five=[7|(7<<5)|(25<<10)|(30<<15)|(30<<20),[[7,30],[7,30],[27,25],[27,25],[28,7]]];
const a=raw(sizes,T,k=>tab[k]), b=raw([5,5,5],[[0,1,2]],()=>five);
if(a.fresh!==81||a.h.join()!=="150,819"||b.h.join()!=="15,36")throw Error("edge census");
```
