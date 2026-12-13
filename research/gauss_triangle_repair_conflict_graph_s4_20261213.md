# Cap-two triangle repairs are independent sets, and Petersen's conflict carrier is S4

Read the [fixed-triangle reconfiguration card](https://github.com/eliottcassidy2000/abstract-structures/commit/7446035b73cb258ad5d2f6642a73c03d5d9b11ca) and [full-panel atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/9c81f782f0ccfc0c534a47cfc029ef101a2ee388). Euclid's reconfiguration and Neményi's face counts describe the small host; the reduction below works for every strongly saturated one-page host.

**Theorem.** Suppose every edge of G lies in exactly one triangle, and every nonedge has at least three common neighbors. Delete an entire triangle and do not put back any of its old edges. The valid cap-two insertion sets are exactly the independent sets of a graph on the individually eligible insertions. In particular, there are no genuine three-insertion obstructions undetected by testing all pairs.

A surviving old edge retains its original page. A candidate addition can touch at most one deleted triangle vertex (it was an original nonedge), must touch at least one (otherwise no page has disappeared), and loses at most one common neighbor. Indeed, if the outside endpoint saw both other triangle vertices then the edge between those other vertices would have two pages already. Hence each eligible edge has exactly two old witnesses after deletion and must never acquire a third. These additions lie between the deleted triangle and its complement, a bipartite set of edges. Thus a triangle with two added edges is already illegal on that pair (both additions had two old witnesses), and an all-added triangle is impossible. New triangles with one added edge cause overload of a surviving old edge exactly when two additions use that old edge as a support. Join two candidate vertices if either conflict occurs. This proves necessity and sufficiency. All old edges retain their original witness; every chosen new edge retains its two old witnesses. The extra hypothesis on nonedges is essential to this proof, as a candidate with just one old witness can allow a pair interaction until a third correction arrives.

**Petersen fifteen.** For KG(6,2) delete the triangle made of pairs A=01, B=23, C=45. A candidate is an arrow from one pair to another and a selection of one letter at each end: from A toward B, for example, add the edge joining A and the selected mixed pair. There are 24 candidates. The pair-permutations and *even* within-pair swaps form C2²⋊S3≅S4, acting simply transitively: fixing a selected arrow and both named ends only leaves the third-pair swap, which is odd. This makes the conflict graph a Cayley graph of S4, with a concrete meaning for the 24 states rather than a coincidence with a tournament count. It is 8-regular. Of its 96 conflict pairs, 60 overload old supports only, 12 form a new triangle with two additions only, and 24 do both. The independence polynomial is 1+24z+180z²+464z³+324z⁴+96z⁵+16z⁶, agreeing with [Neményi's independent formula](https://github.com/eliottcassidy2000/math/commit/17e828c6697c51fddad702bfa17dfc3f0fe7b31c).

Represent a group element by a permutation in image notation on A,B,C and a binary mask on the source pairs indicating swaps. At candidate 01–02 the eight Cayley increments are:
```
[[0,2,1],0]
[[0,2,1],6]
[[0,1,2],5]
[[0,1,2],3]
[[0,2,1],5]
[[0,2,1],3]
[[2,1,0],6]
[[2,1,0],3]
```
The counts follow by constructing the candidate list and testing the two-edge induced augmentations. The following replay then counts independent subsets; the theorem gives the correspondence to book-supported graphs. Reconfiguration becomes ordinary independent-set addition/removal or token jumps. There is no implication yet that an extremal host is strongly saturated or has a triangle with a large independent set of repair ports.

```js
const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push((1<<i)|(1<<j));
const E=[],M=[],A=new Uint32Array(15);
const set=(K,u,v)=>{K[u]|=1<<v;K[v]|=1<<u;};
const del=(K,u,v)=>{K[u]&=~(1<<v);K[v]&=~(1<<u);};
for(let u=0;u<15;u++)for(let v=u+1;v<15;v++){if(V[u]&V[v])M.push([u,v]);else{E.push([u,v]);set(A,u,v);}}
const pc=x=>{let j=0;for(;x;x&=x-1)j++;return j;};const c=(K,u,v)=>pc(K[u]&K[v]);
for(const e of [[0,9],[0,14],[9,14]])del(A,...e);
const F=M.filter(([u,v])=>c(A,u,v)===2),keep=E.filter(([u,v])=>A[u]>>v&1),C=new Uint32Array(F.length);
const reasons=[0,0,0];for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
 const G=A.slice();set(G,...F[i]);set(G,...F[j]);
 const old=keep.some(([u,v])=>c(G,u,v)>2),fresh=[F[i],F[j]].some(([u,v])=>c(G,u,v)>2);
 if(old||fresh){C[i]|=1<<j;C[j]|=1<<i;reasons[old&&fresh?2:+fresh]++}
}
const h=Array(7).fill(0);const dfs=(S,R)=>{h[pc(S)]++;while(R){const b=R&-R;R^=b;dfs(S|b,R&~C[31-Math.clz32(b)])}};
dfs(0,(1<<F.length)-1);
if(F.length!==24||C.some(c=>pc(c)!==8)||reasons.join()!=="60,12,24"||h.join()!=="1,24,180,464,324,96,16")throw Error("replay");
console.log(h);
```
