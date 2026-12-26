# Named reversing involution: sharp universal score-erasure budget

**PROVED.** For a fixed named reversing involution on n=2m or 2m+1 vertices (m≥1), erase whole anti edge-orbits and keep all named scores. The erased orientations are universally and uniquely determined iff the corresponding signed multigraph has **vertex-disjoint unbalanced cycles, no balanced cycle, and at most one halfedge per connected component**. Thus the sharp number of erasable orbits is m+floor(m/2), strictly larger than the rank m. The sharp total physical edges hidden is 2m−1+2 floor(m/2) for even n and 2m+2 floor(m/2) for odd n.

This extends [ordinary score-preserving forest erasure](https://github.com/eliottcassidy2000/each-problem/commit/e81f357e8e60fbee2b5d0c6ab6535d020144e97e) to a named symmetry constraint. It concerns universal exact recovery, not an average distortion penalty.

## Exact integer carrier

A reversing involution can have at most one fixed vertex, because two fixed vertices would have their mutual edge reversed into itself. Take one named representative p_i from each transposed pair (p_i,q_i). The degree of q_i is n−1−score(p_i), and a possible fixed vertex has score m. Every anti edge-orbit has one binary orientation choice. Between pair i and pair j the two orbits change the score vector, up to column sign, by e_i−e_j and e_i+e_j. The internal edge of a pair gives e_i; if a fixed vertex exists, the orbit consisting of its two edges to that pair also gives a column e_i up to sign. Frozen orbits contribute a fixed affine constant.

Hence universal recovery is equivalent to absence of a nonzero ternary kernel vector in {−1,0,1} on the erased columns: a relation gives two binary orientations with the same score, using its positive and negative supports, and any collision gives such a relation. All binary choices extend to actual anti tournaments because edge orbits are independent. This is not real-linear independence.

Represent e_i−e_j as a positive signed edge and e_i+e_j as negative; a cycle is balanced when its product of signs is +1. Single-support columns are halfedges (two halfedges at one vertex are allowed as candidates but cannot both be erased). Components refer to ordinary signed edges; multigraph cycles of length two are included.

## Classification by literal cycles

Necessity:
* A balanced cycle admits a nonzero ±1 kernel vector by propagating cancellations around it.
* If two halfedges occur in one component, their connecting simple path (possibly empty) plus the two halfedges supports a ±1 cancellation.
* If there is no balanced cycle, the ordinary graph is a cactus: a theta (three internally disjoint paths between two vertices) has three cycles whose sign product is +1, so at least one is balanced. Distinct cycles meeting in two or more vertices contain a theta (use a path of one cycle leaving and returning to the other). Thus any two distinct cycles meet in at most one vertex. If two unbalanced cycles meet at a vertex, choose ±1 coefficients on each so all other vertices cancel, leaving residual ±2 at the shared vertex. Orient the two choices oppositely and they cancel there too. This tight handcuff is a ternary kernel witness.

Sufficiency: assume the stated graph conditions. Reduce a hypothetical ternary relation modulo two. Summing the equations within each connected component shows an even number of its halfedges occur, therefore none (at most one is available). Now the nonzero ordinary edges have even degree at every vertex. Every bridge is absent, since summing mod-two degrees on one side would otherwise give odd parity. In a cactus with vertex-disjoint cycles the surviving support is a disjoint union of complete cycles. On each unbalanced cycle propagating the integral cancellation returns the negative of the initial coefficient; hence there is no nonzero real relation on the cycle itself. All coefficients vanish. This proves the characterization.

In particular a *loose* handcuff of two disjoint negative digons joined by a bridge is allowed: an ordinary real kernel flow requires twice the magnitude along the bridge. The graph is not a forest, and the integral magnitude bound matters.

## Sharp orbit and physical-edge budgets

Write c for the number of components on the m pair-vertices, q for the number of cycles, and h for the number of halfedges. The graph in the characterization has e=m−c+q ordinary edges, h≤c, and q≤floor(m/2) since all cycles are vertex-disjoint with ≥2 vertices. Thus the erased orbit count e+h≤m+floor(m/2). Attain it by using disjoint unbalanced digons plus an isolated vertex if m is odd, and one halfedge in each component: the actual two cross orbit columns for a digon are e_i−e_j and e_i+e_j.

For even n, each ordinary edge hides two physical edges and each halfedge one. Then 2e+h≤2m−c+2q≤2m−1+2 floor(m/2). Join the disjoint digons and possible singleton by bridges into one component and place one halfedge at any vertex; this attains equality and still attains the orbit maximum.

For odd n a halfedge can hide two physical edges by using the orbit to the fixed vertex. Thus the physical count is ≤2(e+h)≤2m+2 floor(m/2), attained using all halfedges of the construction as fixed-vertex orbits. The n=1 case is vacuous (zero erased).

## Algorithm and archive connections

Check components and their halfedge counts, decompose into biconnected blocks, verify every cyclic block is a single unbalanced cycle, and check no vertex lies in two cyclic blocks. This is a linear-time recognition test on the signed multigraph (parallel edges retained). Recovery then follows by separating the bridge support and solving the signed cycle and tree constraints; uniqueness alone does not require constructing an arbitrary nonrealizable score vector.

- [Ordinary named score erasures](https://github.com/eliottcassidy2000/each-problem/commit/e81f357e8e60fbee2b5d0c6ab6535d020144e97e): unrestricted binary edges correspond to ordinary signed columns with no negative cycle or halfedge.
- [July nested cut/cycle archive](https://github.com/eliottcassidy2000/math/commit/549b9e0df61ecf3b6f48bb688f9f5ad99eb2ee79) uses ordinary characteristic-two incidence; here reduction mod two detects surviving cycles but the signs determine cancellation over integers.
- [Marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) retains the actual integral marks. Here the ternary restriction gives a different result from the rational kernel dimension.

## Reproducible finite check

Enumerate all column subsets for m=1,2,3, and up to nine columns for m=4, with one candidate halfedge per coordinate and both cross-sign columns per pair. Compare injectivity of all binary subset sums against the literal signed-cycle characterization. The counts are 2,16,512,50643 banks, no mismatches. Max orbit counts 1,3,4,6 and max even-order physical counts 1,5,7,11. Duplicate halfedges are separately covered by the two-halfedge witness. The all-size proof is independent of this finite check.

```js
function columns(m){const c=[];for(let i=0;i<m;i++){let z=Array(m).fill(0);z[i]=1;c.push({v:z,ends:[i],sign:0})}for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let s of [-1,1]){let z=Array(m).fill(0);z[i]=1;z[j]=s;c.push({v:z,ends:[i,j],sign:-s})}return c}
function noCollision(m,cols){let seen=new Set(["0,".repeat(m-1)+"0"]),vectors=[Array(m).fill(0)];for(let c of cols){let add=[];for(let x of vectors){let y=x.map((v,i)=>v+c.v[i]),key=y.join(",");if(seen.has(key))return false;seen.add(key);add.push(y)}vectors.push(...add)}return true}
function predicted(m,cols){let A=Array.from({length:m},()=>[]),hs=Array(m).fill(0);cols.forEach((c,k)=>{if(c.ends.length===1)hs[c.ends[0]]++;else {let [i,j]=c.ends;A[i].push([j,k,c.sign]);A[j].push([i,k,c.sign])}});
let visited=new Set();for(let i=0;i<m;i++)if(!visited.has(i)){let Q=[i];visited.add(i);let h=0;for(let u of Q){h+=hs[u];for(let [v] of A[u])if(!visited.has(v)){visited.add(v);Q.push(v)}}if(h>1)return false}
let seen=new Set(),counts=Array(m).fill(0);for(let i=0;i<m;i++){function dfs(u,vs,es,sg){for(let [v,k,s] of A[u]){if(es.includes(k))continue;if(v===i&&es.length>=1){let key=[...es,k].sort((a,b)=>a-b).join(",");if(seen.has(key))continue;seen.add(key);if(sg*s===1)throw 0;for(let w of vs)if(++counts[w]>1)throw 0}else if(v>i&&!vs.includes(v))dfs(v,[...vs,v],[...es,k],sg*s)}}try{dfs(i,[i],[],1)}catch{return false}}
return true}
for(let m=1;m<=4;m++){let C=columns(m),max=0,maxphys=0,bad=0,checked=0;for(let S=0;S<(1<<C.length);S++){let cs=C.filter((_,i)=>S&(1<<i));if(m===4&&cs.length>9)continue;let a=noCollision(m,cs),b=predicted(m,cs);if(a!==b)bad++;checked++;if(a){max=Math.max(max,cs.length);maxphys=Math.max(maxphys,cs.reduce((s,c)=>s+c.ends.length,0))}}console.log({m,checked,bad,max,maxphys})}
```
