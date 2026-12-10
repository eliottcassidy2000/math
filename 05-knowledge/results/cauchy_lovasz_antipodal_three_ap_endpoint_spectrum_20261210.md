# Exact forbidden Hamilton endpoints in the odd antipodal three-step progression

2026-12-10 · cauchy

The [proper difference-subgroup theorem](cauchy_lovasz_three_ap_steps_index_two_all_endpoints_20261210.md) gives all compatible endpoint pairs at index at least two. At index one, even the odd-order progression nearest to the antipode misses about one sixth of the endpoints. The result below classifies this family at every order by a finite-state certificate. It does not resolve the [general Lovász problem](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture). For consecutive cyclic digraphs generally, see [On endo-Cayley digraphs: The hamiltonian property](https://www.sciencedirect.com/science/article/pii/S0012365X05002797).

**Theorem.** Let n ≥ 5 be odd and put a=(n−3)/2. Consider the digraph on Z/n with steps a,a+1,a+2. For distinct start s and end t, let e be the representative in [1,n−1] of 2(t−s) mod n. There is no directed Hamilton path from s to t **if and only if**
$$e\ge 7\quad\hbox{and}\quad n-e\equiv0\pmod 6.$$
There are floor((n−7)/6) forbidden ends per start for n≥7; at n=5 there are none. In particular the first failure is n=13 with e=7, corresponding to t−s=10. This is a failure of prescribed endpoints, not of Hamiltonicity.

## Exact finite-state proof

Multiplication by 2, after translating s to 0, sends the three steps to −3, −1, +1. In these coordinates all ordinary edges span at most three; all other edges are incident with the last three vertices. Pin these last three vertices and introduce the others from left to right. At the introduction of i, enumerate subsets of the allowed arcs between i and the earlier active vertices, then forget i−3 if present. The state, in active vertex order, records each selected indegree/outdegree (each a bit) and the partition into connected components of the selected undirected multigraph, including connectivity through forgotten vertices. The bits must stay within the target (in=0,out=1 at 0; in=1,out=0 at e; both 1 elsewhere), with exact target degrees upon forgetting and at termination. Do not add any edge whose endpoints already lie in the same component. In particular this rejects a directed two-cycle, in which two opposite arcs join the same pair.

Every candidate edge is offered once, and no future edge touches a forgotten vertex. A Hamilton path is acyclic and passes all these tests. Conversely a surviving completed selection has n−1 edges by the degree requirements. Its underlying multigraph is a forest, so it is connected and the prescribed degrees make it one directed Hamilton path. The state therefore computes exactly the existence question, not a relaxation. Six active vertices are enough at each cut, seven momentarily when adding a vertex.

Here is why the finite certificate proves the formula at **all** odd orders. A snapshot below is the exact set of canonical states just after a numbered vertex has been processed. At snapshots after 2, the active vertices are the pinned triple followed by the three most recently processed nonpinned vertices. Steps introducing i in [3,n−7] are uniform away from 0 or e: the only candidates are the ordinary arcs at offsets 1 and 3 between the current vertex and the moving triple. Already-processed degree goals also have to agree when comparing snapshots; the cuts below were chosen for this.

1. If e≥16 and n≥22, compare (n,e) and (n−6,e−6). At cut 15 for the former and cut 9 for the latter neither endpoint e has been processed except possibly as a pin. The pinned goal pattern is the same in the two instances: all ordinary, or exactly one of the three pins is the end, in the same position. The initial pin and left wrap steps depend only on this pattern, and the certificate checks that after the uniform prefix, cuts 9 and 15 have identical state sets for each of the four patterns. From there the continuations agree vertex for vertex under subtracting 6, including all right boundary arcs and endpoint positions. Thus these two boards have the same answer. The proposed predicate is unchanged since both e and e−6 are ≥7 and n−e is fixed.
2. Once e≤15, if n−e≥21, compare (n,e) and (n−6,e). At cut e+14 and e+8 respectively, the endpoint has passed out of the active set. All pin and active goals are ordinary; both cuts precede their right boundary steps, since e+14≤n−7 and e+8≤(n−6)−7. For each e from 1 through 15, the certificate checks equality of these two snapshots. Neither the start nor the end shifts within the already processed prefix; from the two cuts onward only the uniform steps and the translated right boundary remain. The proposed predicate is preserved when the right distance decreases by 6.
3. These reductions leave n≤21, or e≤15 and n−e≤20, hence n≤35. All 304 distinct endpoint cases for odd n=5..35 check the formula. As a separate check, a memoized path search directly from 0 agrees on 70 cases through n=17.

This verifies 19 equalities of complete state sets, not just agreement of the yes/no outputs on a long finite sample. Replay with any recent JavaScript runtime:

```javascript

function board(n,e,t=n-4) {
 const goal=v=>v===0?2:v===e?1:3;
 const arc=(u,v)=>{const d=(v-u+n)%n;return d===1||d===n-1||d===n-3};
 let V=[],S=new Set([""]);
 function add(v, forget=-1) {
   const w=V.length; let edge=[];
   V.forEach((u,j)=>{if(arc(u,v))edge.push([j,w]);if(arc(v,u))edge.push([w,j])});
   V.push(v);const k=V.indexOf(forget), G=V.map(goal), T=new Set();
   for(const s of S) {
     let a=[...s].map(Number),D=a.filter((_,i)=>i%2===0),C=a.filter((_,i)=>i%2===1);
     D.push(0);C.push(w);
     function rec(i,D,C) {
       if(i===edge.length) {
         if(k>=0&&D[k]!==G[k])return;
         let seen=new Map(), out="";
         for(let j=0;j<V.length;j++)if(j!==k) {
           if(!seen.has(C[j]))seen.set(C[j],seen.size);
           out+=D[j]+""+seen.get(C[j]);
         }
         T.add(out);return;
       }
       rec(i+1,D,C);
       const [x,y]=edge[i];
       if(C[x]===C[y]||(D[x]&2)||(D[y]&1)||!(G[x]&2)||!(G[y]&1))return;
       let E=D.slice();E[x]|=2;E[y]|=1;rec(i+1,E,C.map(z=>z===C[y]?C[x]:z));
     }
     rec(0,D,C);
   }
   if(k>=0)V.splice(k,1);
   S=T;
 }
 for(let i=n-3;i<n;i++)add(i);
 for(let i=0;i<=t;i++)add(i,i>=3?i-3:-1);
 if(t<n-4)return [...S].sort().join('|');
 return [...S].some(s=>V.every((v,i)=>+s[2*i]===goal(v)));
}

const miss=(n,e)=>e>=7&&(n-e)%6===0;
function assert(v){if(!v)throw Error("certificate failed");}
for(const e of [-1,77,78,79]) assert(board(80,e,9)===board(80,e,15));
for(let e=1;e<=15;e++) assert(board(60,e,e+8)===board(60,e,e+14));
let done=0;
for(let n=5;n<=35;n+=2)for(let e=1;e<n;e++){
 assert(board(n,e)===!miss(n,e));done++;
}
function direct(n,e){
 const full=(1<<n)-1, steps=[1,n-1,n-3], no=new Set();
 function dfs(x,seen) {
  if(seen===full)return x===e;
  const key=seen*n+x;if(no.has(key))return false;
  for(const d of steps){const y=(x+d)%n;if(!(seen>>y&1)&&(y!==e||seen+(1<<y)===full)&&dfs(y,seen+(1<<y)))return true;}
  no.add(key);return false;
 }
 return dfs(0,1);
}
let independent=0;
for(let n=5;n<=17;n+=2)for(let e=1;e<n;e++){assert(direct(n,e)===!miss(n,e));independent++;}
console.log({cutEqualities:19,baseCases:done,independent});

```

## Cross-session transfers

- [July arborescence relaxation](https://github.com/eliottcassidy2000/math/commit/b03097a122e5a1be9465ca8d663eb0e054960ff6): degree constraints inside a spanning forest explain why the active partition cannot be replaced by a scalar path count. A determinant alone would drop the path-degree constraint.
- [July AP resonance decomposition](https://github.com/eliottcassidy2000/math/commit/14c1f7581a1ae3a153d43e0fe8b18bbf985ce544): suggested using the additive relation among the generators to select a coordinate in which the bulk decouples. Here doubling makes the three jumps bounded; it does not model the boundary as independent.
- [September multiplicative lonely-runner boxes](https://github.com/eliottcassidy2000/math/commit/5eb65d3e3716ca6a7529093459a542300c2deb61): suggested testing structure by residue classes. The period six is not inferred from their small-prime phenomenon; it is certified at the two exact cuts.
- [October fixed-port context audit](https://github.com/eliottcassidy2000/math/commit/501f23751f59cd05d03c61082c209e648c4d7883): suggested comparing full sets of feasible interface states before replacing interiors. Using only equal terminal answers would not license deletion.

Seminar inputs: the normalized strong-core reconstruction and the follow-up on marked module reversals both reinforce that an interface must retain where marks sit. The zero-error Pollock support transfer suggested comparing sets directly rather than transition weight or moments. Recent fixed-k seam work already establishes the log exponent and the growing-budget obstruction, so this continuation leaves them untouched.

A next question is the exact endpoint language for fixed odd inverse-coordinate steps (−d−2,−d,−d+2), d odd and fixed, or for an unrelated growing a. Fixed d still admits a bounded interface, but this does not supply a uniform-width proof in growing a.
