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

## Fixed-parameter repair: enumerate only branching link bits

For an arbitrary marked triangle set let t be the number of edges lying in at least three marked triangles. The exact weighted loss on a deck-reversing double is computable in `4^t poly(input)` time, without requiring the cover to be connected. Thus the hardness above needs a growing collection of high-book edges; sparse exceptions to book two are tractable.

At each incidence of an edge e with its endpoint v put a bit b(v,e) for whether the edge points out at (v,0). For an edge uv, its voltage is `1+b(u,e)+b(v,e)` over F₂. For a face f with incident edges e and e' at corner v, put `c(v,f)=1+b(v,e)+b(v,e')`. The sum of these three corner bits is exactly the face voltage. It must therefore be even for the face to lift, and then the face is cyclic exactly when all its corners are zero. A branch vertex of a link is precisely one endpoint incidence of a high-book edge. Guess the bits at these 2t incidences, then split each branch vertex into one degree-one copy per incident link edge, keeping its guessed bit at each copy.

In each resulting link component the only constraints are:
* a cycle has XOR of its corner bits equal to its length mod two;
* a path with both endpoint bits fixed has XOR equal to its length plus the XOR of the pins;
* a path with at most one pin allows any corner word.
These are necessary by telescoping the edge equations, and sufficient by propagating from a fixed endpoint, or choosing one starting bit when none is fixed. Each corner belongs to at most one parity equation. This is the key property restored by conditioning.

Make one auxiliary vertex per constrained component, with its required parity, and one even vertex per triangle. Connect them by an edge for each corner; attach unconstrained corners to a single dummy vertex whose prescribed parity makes the total demand even. Each auxiliary corner edge has cost half the weight of its triangle. An even triangle vertex of degree three selects zero or two edges. Thus the total weighted transitive cost is exactly the cost of a minimum join for the odd-demand set, allowing parallel edges. Minimize over the guesses; a minimum join can be computed in polynomial time by shortest paths and weighted perfect matching with nonnegative costs. Propagating the recovered corner bits reconstructs every local orientation and then its voltage cover. This gives an exact algorithm independent of the number or overlap pattern of link cycles. It doesn't impose a connectivity condition on the output cover.

The extra replay compares the complete projected feasible corner languages, not just the optima, on two fixtures with one and two original branch edges (5,120 assignments in all).

```js
function compare(F){
 let n=Math.max(...F.flat())+1;
 const edges=Array.from({length:n},()=>[]);
 F.forEach((t,i)=>t.forEach((v,j)=>edges[v].push([t[(j+1)%3],t[(j+2)%3],3*i+j])));
 const pins=[],nodes=[], constraints=[];
 edges.forEach((E,v)=>{
  const L=Array.from({length:n},()=>[]);for(const [x,y,c] of E){L[x].push([y,c]);L[y].push([x,c])}
  nodes.push(L);
  const S=new Map();for(const [i,x] of L.entries())if(x.length>=3){S.set(i,pins.length);pins.push([v,i]);}
  const seen=new Set();
  const search=(u,w,c)=>{const ds=[], ps=[];let at=u,to=w,id=c;
   for(;;){A(!seen.has(id));seen.add(id);ds.push(id);
    if(S.has(to)){ps.push(S.get(to));break}
    const next=L[to].find(([k,c])=>c!==id);
    if(!next||seen.has(next[1]))break;
    [at,to,id]=[to,...next];
   }
   return {ds,ps};
  };
  for(let i=0;i<n;i++)if(L[i].length!==2)for(const [j,c] of L[i])if(!seen.has(c)){
   const r=search(i,j,c);
   if(S.has(i)&&r.ps.length===1){r.ps.push(S.get(i));constraints.push(r)}
  }
  for(const [i,j,c] of E)if(!seen.has(c)){const r=search(i,j,c);A(r.ps.length===0);constraints.push(r)}
 });
 let plain=Infinity,split=Infinity, checks=0;
 for(let x=0;x<4**F.length;x++){
  const c=Array(3*F.length).fill(0);let loss=0;
  for(let i=0;i<F.length;i++){const k=(x>>(2*i))&3;if(k){loss++;for(let j=0;j<3;j++)c[3*i+j]=+(j!==k-1)}}
  const ok=nodes.every(L=>{const b=Array(n).fill(null);for(let i=0;i<n;i++)if(b[i]===null){b[i]=0;const Q=[i];for(let k=0;k<Q.length;k++)for(const [y,j] of L[Q[k]]){const z=1^c[j]^b[Q[k]];if(b[y]===null){b[y]=z;Q.push(y)}else if(b[y]!==z)return false}}return true});
  let rec=false;for(let a=0;a<1<<pins.length&&!rec;a++)rec=constraints.every(({ds,ps})=>ds.reduce((s,i)=>s^c[i],0)===ps.reduce((s,i)=>s^(1&a>>i),ds.length&1));
  A(ok===rec);if(ok)plain=Math.min(plain,loss);if(rec)split=Math.min(split,loss);checks++;
 }
 return {triangles:F.length,pins:pins.length,checks,plain,split};
}
const A=x=>{if(!x)throw Error("split mismatch")};
console.log([compare([[0,1,2],[0,1,3],[0,1,4],[0,2,3],[1,2,3]]),compare([[0,1,2],[0,1,3],[0,1,4],[0,2,3],[1,2,3],[2,3,4]])]);
```
