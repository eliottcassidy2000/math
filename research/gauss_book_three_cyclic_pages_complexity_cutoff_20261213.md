# The book-two repair algorithm stops sharply at book three

**Result.** Maximizing the number of cyclic marked triangles on a book-preserving, deck-reversing double cover is APX-complete already for graphs with book cap three. The decision version is NP-complete there. Minimizing the transitive loss does not admit a PTAS unless P=NP. This holds for nonnegative unit weights, even if every marked triangle contains the same apex and every other link is a star plus possible isolated vertices. A connected double can be required. This is a sharp book-cap boundary for [Weil's two-sheet minimum-join algorithm at cap two](https://github.com/eliottcassidy2000/math/commit/ec9b95c596008fcb2d51072eb1f1436b203c7fe5), not a claim that *same-order* optimization at cap two is polynomial. It is not an answer to the extremal limits of Erdős #600.

## An exact reduction and why covers cannot help it

Take any simple subcubic graph G with m edges. [Alimonti and Kann prove cubic MaxCut is APX-complete](https://doi.org/10.1016/S0304-3975(98)00158-3). Replace every edge by an internally disjoint path of length three to get a triangle-free subcubic rim H. With endpoint colors fixed, a length-three path crosses the cut three times if the ends differ, and at most twice (attainably) if the ends agree. Thus
```
MaxCut(H) = 2m + MaxCut(G).
```
Put an apex a over H, joined to every rim vertex. Every triangle is an apex triangle, spokes lie in at most three triangles, and each rim edge lies in precisely one. The in-out classes at the apex give a cut on H. A triangle can be cyclic exactly when its rim edge crosses this cut, and each crossing can be realized independently by orienting that rim edge. This is [Shannon's general book-preserving link bound](https://github.com/eliottcassidy2000/abstract-structures/commit/73a0e1e405963c26c49283f9d27b312f9a92eb59) in the one-bank case.

On any triangle-preserving graph cover, each lift of the apex sees an isomorphic copy of H inside its link: the unique lifted spokes determine the link vertices and the lifted triangles determine exactly the original rim adjacency. So at most MaxCut(H) pages are cyclic per sheet, regardless of the degree of the cover or deck symmetry. The trivial double attains equality by putting the orientation and its converse on the two sheets. To require a connected double, attach a fresh four-cycle at the apex and choose nonzero switching voltage on just one of its edges. That cycle has no triangles and its edges consume no book budget. The cone still lifts as two opposite-oriented copies, but the extra cycle connects the sheets. Its orientation can be chosen freely on one lift of every edge and reversed by the deck action on the other. No new marked triangles occur.

## Approximation transfer

Decode the spoke cut from either sheet of a deck-reversing solution, then restrict to the old vertices of G. For any solution of score Z per sheet, the number decoded in G is at least Z−2m, because every path pays at most two before its endpoint-separation bonus. Consequently the loss below MaxCut(G) is bounded by the loss below the target optimum, with constant one. Also the target maximum is at most 5 MaxCut(G), since MaxCut(G)≥m/2. This is an L-reduction. The maximizing problem belongs to APX: use the trivial double, find a base orientation with at least one quarter of marked pages cyclic by conditional expectation over independent fair edge orientations, then put its converse on the second sheet. For a version whose feasible cover is required to be connected, the reduction already works on the explicit subclass with the attached four-cycle, where the same construction supplies that approximation. The decision problem belongs to NP because the cover and orientations are short certificates.

The minimum loss per sheet of the constructed graph is exactly m−MaxCut(G), at most MaxCut(G). The objective gap again bounds the decoded cut gap. This proves the claimed hardness of minimizing loss, without claiming membership in APX for the minimization problem. Given a target orientation on a larger cover, choosing the best-scoring apex sheet gives the same lower-bound decode for its average score.

The replay checks the odd subdivision identity on all 64 four-vertex graphs, brute-forces the cone orientation on the 41 triangle-free ones, and includes the pentagonal rim. Hardness follows from the reduction, not from this finite replay.

```js
function assert(q){if(!q)throw Error("mismatch")}
function H(n,E){let k=n;const edges=[];for(const [u,v] of E){edges.push([u,k],[k,k+1],[k+1,v]);k+=2}return [k,edges]}
function cut(n,E){let ans=0;for(let s=0;s<1<<n;s++)ans=Math.max(ans,E.reduce((a,[u,v])=>a+(((s>>u)^(s>>v))&1),0));return ans}
function cone(n,E){let best=0;for(let s=0;s<1<<n;s++)for(let b=0;b<1<<E.length;b++){
  let v=0;for(let i=0;i<E.length;i++){const [x,y]=E[i],vx=(s>>x)&1,vy=(s>>y)&1,ux=(b>>i)&1;v+=Number(vx!==vy&&vx===ux)}
  best=Math.max(best,v)
}return best}
let cases=0,cones=0;const K=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
for(let b=0;b<64;b++){const E=K.filter((_,i)=>b>>i&1),[n,F]=H(4,E);
 assert(cut(n,F)===2*E.length+cut(4,E));cases++;
 const m=new Set(E.map(([u,v])=>4*u+v));
 if(!E.some(([u,v])=>[0,1,2,3].some(w=>u<v&&v<w&&m.has(4*u+w)&&m.has(4*v+w)))){assert(cone(4,E)===cut(4,E));cones++}
}
const C=Array.from({length:5},(_,i)=>[i,(i+1)%5]);assert(cone(5,C)===4);
console.log({cases,cones,pentagon:4});
```
