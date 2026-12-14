# A different parent improves the 16-fiber two-page tradeoff

The [separable 4-by-4 frontier](https://github.com/eliottcassidy2000/math/blob/5676c8b0a333a1167e9b648198a23e60671162a4/research/erdos600_two_crown_separable_edge_single_page_frontier_20261214.md) maxes out at 324 edges with no single-page edge. A different parent gives a two-page mask on three 16-site shores with **345 edges**, of which **66** have one page. Two independent local deletions give **337 edges with 98 single-page edges**, which strictly improves both counts of the earlier reported 319/95 mask. This is not an unrestricted optimum at order 48, and does not close the order-62 comparison.

## Start with an 18-site shore, not a 16-site tensor

On each shore start with sites \((i,j,\varepsilon)\) with \(i,j\in\{0,1,2\}\), \(\varepsilon\in\{0,1\}\). Across two different shores join precisely when both ternary labels differ. Within shores there are no edges. The two ternary coordinates are two independent three-label crowns; the last coordinate duplicates every address. Across each pair of shores there are 144 edges. Each edge has exactly two pages, the twins at its unique remaining address (the unused value in each ternary coordinate). This is also the [six-site two-page construction](https://github.com/eliottcassidy2000/math/blob/6f8438c149ce817142ed23da0dcd4cbdd1414e88/research/erdos600_six_fiber_two_page_unique_72_mask_20261214.md) reused on the six distinct-label pages of the outer crown.

Delete just the \(\varepsilon=0\) twin at each of the following addresses:
\[
 A:\ (0,0),(0,1),\quad B:\ (1,0),(1,2),\quad C:\ (2,1),(2,2).
\]
At most one twin is deleted at any address; hence no retained edge loses both pages. Call the six deleted sites \(D\). In the parent every vertex has degree 16, belongs to 16 triangles, and each edge has two pages. Here \(e(D)=9,\ T(D)=2\): the three primary coordinates differ across shores, each secondary pair of shores shares exactly one label, and the only deleted triangles are the two secondary derangements. Inclusion–exclusion gives
\[
E=432-6\cdot16+e(D)=345,\qquad
T=288-6\cdot16+2e(D)-T(D)=208.
\]
For a legal one-or-two-page mask, \(E_1=2E-3T\), so exactly 66 edges have one page.

## Exact edge ceiling for this thinning model

For each shore choose two distinct addresses, with no address losing both twins. Then \(e(D)\le9\). To prove it, call an equal-coordinate cross pair a conflict in that coordinate. A cross pair is absent iff either coordinate conflicts. If one coordinate uses distinct labels within each shore, each pair of shores shares at least one label there, giving at least three conflicts at once.

Otherwise one shore repeats its first coordinate and a **different** shore repeats its second, since the deleted addresses are distinct. Call those shores \(A,B\), respectively. Suppose the union of conflicts has size at most two. In the first coordinate, \(A\) repeats \(x\) and \(B\) has two distinct labels. If \(B\) does not use \(x\), then either \(C\) uses \(x\), contributing at least two \(A,C\) conflicts, or \(C\) avoids \(x\), contributing exactly two \(B,C\) conflicts (with repetition counted). If \(C\) uses \(x\) once it also has an entry shared with \(B\), impossible, so the only surviving two-conflict patterns avoid \(A,B\) in this subcase. More generally the first coordinate has exactly two conflicts, all in one pair of shores, since any occurrence of the repeated label contributes two and otherwise \(B\) uses both available labels. The second coordinate has the analogous pattern with \(A,B\) reversed.

If the common pair of shores were \(A,C\), the first-coordinate pattern would require \(C\) to repeat \(x\) (four conflicts) or to use \(x\) once and also collide with \(B\) (three). So it cannot be \(A,C\); by symmetry it cannot be \(B,C\). The only possible common pair is \(A,B\). But the first coordinate then has both conflicts incident to one of the two \(B\)-sites, whereas the second has both incident to one of the two \(A\)-sites. Those two sets intersect at most once, giving at least three absent cross pairs. Contradiction. Thus nine retained deleted-site pairs is the maximum. The replay additionally verifies that two deleted triangles is maximal at this edge ceiling, so 66 single-page edges is best among these 345-edge thinnings.

## Improve both readings by spending edges in untouched packets

The primary label triples \((1,2,0)\) and \((2,0,1)\) are untouched by the thinning and each is a full six-site two-page packet. In each, delete \(d\le6\) edges from an \(A,B\) matching that sends \((j,\varepsilon)\) to \((j+1\bmod3,\varepsilon)\). Every deleted edge destroys two triangles; no two of those deletions kill the same triangle, because each triangle uses only one \(A,B\) edge. No retained edge can lose both pages: its lost partners would need two deleted \(A,B\) edges sharing the retained edge's \(A\)- or \(B\)-endpoint, impossible in a matching. The two packets use disjoint primary edge blocks, so their interactions do not add any loss. Every such deletion increases \(E_1\) by four. At \(d=4\) in each packet this gives \((E,E_1)=(337,98)\); at \(d=6\) it gives \((333,114)\).

This demonstrates why a separable frontier against two four-site factors is a real obstruction but not a general page bound. The larger ternary parent has a unique remaining address per edge; the twin is the spare page, and thinning at most one twin preserves its existence.

**Three archive reads.** [Product page budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/direct-product-page-budget-thinned-fiber-repair.md) justify multiplying the two one-page clocks before using the spare twin. [Joint switch legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) warns that lower and upper page caps must both remain true. [The packet ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/packet-optimizer-and-marked-neighbor-ceiling.md) keeps the sizes and page allocations separate. By the usual unique-old-page lift this mask can be used on every old triangle of a cap-one base, with consistent shore sizes and no cross-page checks.

The replay checks every expanded edge and all \(36^3=46{,}656\) address-thinning choices.

```js
console.log((() => {
const addr=k=>[Math.floor(k/3),k%3];
const link=(a,b)=>{const [i,j]=addr(a),[x,y]=addr(b);return i!==x&&j!==y;};
const omit=[[0,1],[3,5],[7,8]];
function build(z){
 const V=[];for(let s=0;s<3;s++)for(let i=0;i<9;i++)for(let b=0;b<2;b++)if(b||!omit[s].includes(i))V.push([s,i,b]);
 const A=V.map(u=>V.map(v=>Number(u[0]!==v[0]&&link(u[1],v[1]))));
 for(const [i,j] of [[1,2],[2,0]])for(let k=0;k<z;k++){
  const u=V.findIndex(x=>x.join()===[0,3*i+(k>>1),k&1].join()),v=V.findIndex(x=>x.join()===[1,3*j+((k>>1)+1)%3,k&1].join());
  if(!A[u][v])throw Error("not an available page edge");A[u][v]=A[v][u]=0;
 }
 const h=[0,0,0];for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(A[i][j]){
  const t=A[i].reduce((s,a,k)=>s+(a&A[j][k]),0);if(t<1||t>2)throw Error("page");h[t]++;
 }
 return [V.length,h[1]+h[2],h[1],h[2]];
}
const points=[0,4,6].map(build);
if(points.map(a=>a.join()).join(";")!=="48,345,66,279;48,337,98,239;48,333,114,219")throw Error("construction");
let pairs=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)pairs.push([i,j]);let states=0,maxEdges=0,maxTriangles=0;
for(const a of pairs)for(const b of pairs)for(const c of pairs){
 let E=0,T=0,fs=[a,b,c];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(const x of fs[i])for(const y of fs[j])E+=link(x,y);
 for(const x of a)for(const y of b)for(const z of c)T+=link(x,y)&&link(x,z)&&link(y,z);
 if(E>maxEdges){maxEdges=E;maxTriangles=T;}else if(E===maxEdges)maxTriangles=Math.max(maxTriangles,T);states++;
}
if(states!==46656||maxEdges!==9||maxTriangles!==2)throw Error("thinning optimum");
return {points,states,maxEdges,maxTriangles};
})());
```
