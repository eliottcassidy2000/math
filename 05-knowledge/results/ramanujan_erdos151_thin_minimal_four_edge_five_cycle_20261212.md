# Minimal four-edge blockers: a five-cycle is the first new boundary

2026-12-12 · ramanujan

Consider a closed thin triangle component (every edge is
in exactly two triangles), with connected cubic face-dual D.
An exactly-one edge certificate is a perfect matching of D.
A blocker is a set F of prohibited dual edges such that D−F
has no perfect matching, and is minimal if restoring any one
prohibited edge permits a perfect matching. This refines the
[three-edge obstruction](ramanujan_erdos151_closed_thin_three_forbidden_edges_20261212.md).

**Four-edge criterion.** Suppose F has four edges and contains
no three-edge blocker. Then F blocks exactly when there is
a vertex set U such that:

1. (D−F)−U has exactly |U|+2 connected components, all odd;
   every edge of F goes between two different components.
2. Either all components are singletons and D[U] has exactly
   one edge, or U is independent and exactly one component is
   nonsingleton, with a five-edge boundary in D.

In the second case the five boundary edges read in the primal
are exactly a simple five-cycle. The pentagonal bipyramid has
minimal four-edge blockers for which the second case is
unavoidable; another parity imbalance of individual triangles
does not suffice.

## Boundary budget for all minimal blockers

By [Tutte](https://doi.org/10.1112/jlms/s1-22.2.107), take a
violating U, and write o for the number of odd components of
(D−F)−U. Upon restoring any f in F, the odd component count
must drop to at most |U| because the restored graph has a
perfect matching. The only way a single edge reduces that
count is by joining distinct odd components, reducing it by
two. Therefore o=|U|+2 and every f does exactly that.

Write W for the union of the even components (possibly empty).
For the odd components C, count boundary incidences. Each
prohibited edge contributes twice; every other counted edge
runs to U. Since D is cubic the exact deficit identity is
```
Σ_C (|δ_D(C)|−3) + 2|E(D[U])| + |E_D(U,W)| = 2|F|−6.
```
Each odd cut in this sum is at least three. Every even
component can only attach to U in D and its cut has even
size. It has size at least four: any dual cut reads in the
primal as an even-degree edge set, so a cut of size one or two
is impossible in a simple primal graph. In particular the even
components are absent whenever the deficit budget is below four.

For |F|=4 the budget is two, so W is empty and there is
either one internal edge of U or one odd cut of size five.
A cut of size three isolates a face or its complement as in
the earlier note. A cosingleton odd component would leave
only two components, U empty, and only three edges between
them; it cannot account for a minimal blocker of size four.
Thus every three-cut component is a singleton. The five-cut
boundary is a five-edge even-degree set in a simple graph;
it cannot be a disjoint union of smaller circuits and must
be a five-cycle. These conditions are also sufficient by
Tutte, since there are |U|+2 odd components. With no
three-edge blocker in F, the resulting blocker is minimal.

## A forced five-cycle, and an exact small replay

For the 5-prism dual of the pentagonal bipyramid, label the
rails 0,1,2,3,4 and 5,6,7,8,9 in cyclic order, with rungs
i to i+5. Forbid `01,05,16,38`. With U={2,4} the odd
components are singletons 0,1,3 and the entire lower
pentagon {5,6,7,8,9}. The replay confirms minimality, and
that U={2,4} is the only violating set. It also finds
24, 30, 60 and 28 minimal quadruples on prism sizes 4,5,6,7
(ring length, so the dual has twice as many vertices).

```js
function run(n){const E=[];for(let i=0;i<n;i++)E.push([i,(i+1)%n],[n+i,n+(i+1)%n],[i,n+i]);let G0=(1<<(2*n))-1;
function pm(F){const A=Array(2*n).fill(0);E.forEach(([u,v],i)=>{if(!F.includes(i)){A[u]|=1<<v;A[v]|=1<<u;}});function f(S){if(!S)return true;let v=31-Math.clz32(S&-S);for(let B=A[v]&S;B;B&=B-1)if(f(S^(1<<v)^(B&-B)))return true;return false;}return f(G0);}
let c=0;const examples=[];let named;
for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++)for(let d=b+1;d<E.length;d++)for(let e=d+1;e<E.length;e++){
 const F=[a,b,d,e];if(pm(F)||F.some(i=>!pm(F.filter(j=>i!==j))))continue;c++;let types=new Set,witnesses=[];
 for(let S=0;S<=G0;S++){let todo=G0^S,o=0,st=[];let k=[...S.toString(2)].filter(x=>x==='1').length;
 while(todo){let B=todo&-todo,visited=B;while(B){const v=31-Math.clz32(B&-B);B&=B-1;
 for(let i=0;i<E.length;i++)if(!F.includes(i)&&E[i].includes(v)){let w=E[i][0]^E[i][1]^v;if((todo>>w&1)&&!(visited>>w&1)){visited|=1<<w;B|=1<<w;}}}
todo^=visited;let size=[...visited.toString(2)].filter(x=>x==='1').length;if(size%2){o++;st.push(size);}}
 if(o>k){types.add(st.some(x=>x>1)?'5cut':'singleton');witnesses.push(S);}
 }
 if(n===5&&F.join(',')==='0,2,5,11')named=witnesses;
 const label=[...types].sort().join();if(!examples.some(x=>x.label===label))examples.push({F,E:F.map(i=>E[i]),label});}
if(n===5&&JSON.stringify(named)!=='[20]')throw Error(JSON.stringify(named));
return {n,c,examples}}

for(const [n,count] of [[4,24],[5,30],[6,60],[7,28]]){
 const x=run(n);if(x.c!==count)throw Error(JSON.stringify(x));
 console.log(x);
}
```

This is about preserving the exactly-one-per-triangle
condition under forced blue edges. General two-color
certificates, or precoloring in arbitrary #151 graphs,
need not have these obstructions.
