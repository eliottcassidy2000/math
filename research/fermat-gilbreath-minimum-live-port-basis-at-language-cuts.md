# The live-port basis of a Gilbreath language cut

[Semantic splitting](https://github.com/eliottcassidy2000/math/blob/b807fdb07a018ac0cbc23b973c20115eee0c0723/research/riemann-gilbreath-semantic-language-splits-beyond-single-nodes.md) asks whether every combination crosses a cut. There is a different question if the named cut states must remain meaningful, or the cut does not split: **which existing vertices can we delete without changing the language?** The correct invariant is the antichain of nonempty prefix/suffix intersections. Ordinary unpointed minimal masks on the two sides cannot compute it.

## The exact seam criterion

Let P(u) be the nonempty mask of states reachable by a prefix u, and Q(v) the nonempty mask from which a suffix v can be read. A retained port set S preserves the whole language iff it meets every nonempty P(u)∩Q(v). Proof: the permissible concatenations through S are exactly those with S∩P(u)∩Q(v) nonempty. Let E be the inclusion-minimal nonempty intersections; then E gives all necessary and sufficient hitting constraints. In particular a port is individually mandatory iff its singleton is an edge of E. The grounded price is the hitting number of E, whereas Boolean factorization can replace a rectangular seam by one **new** vertex. These are different operations.

For each named port s, retain just the inclusion-minimal masks containing s separately on both shores. Form their intersections within that same s, take the union over s, and remove supersets. This produces E exactly. To see completeness, choose any nonempty intersection and s in it. Shrink its two masks individually among masks containing s. Their new intersection still contains s and lies inside the original one. If the original intersection was minimal, the new one is equal to it. All such new intersections are actual intersections, so the final minimum operation is exact. The [anchored transition method](https://github.com/eliottcassidy2000/math/blob/e944441544de103a928aaa1a2eb7ee2f921a6684/research/nemenyi-gilbreath-anchored-antichain-language-splits.md) can produce these per-port minima without ever materializing a word tree. It is essential not to discard the per-port minima after a cut passes the semantic split test.

A two-state counterexample shows why: U={{0},{0,1}} and V={{1},{0,1}}. The ordinary minimal masks are disjoint, but the two singleton intersections not visible after pruning force both states to be retained. Do not enforce multiple independently optimized cut deletions at once: a graph with accepted paths 00 and 11 for a single word admits retaining {0} at the first cut and retaining {1} at the second cut separately, but not simultaneously. Recompute after each deletion if using the criterion at successive cuts.

## Positive difference fixtures, and an unbounded gap between costs

In Riemann's positive fixed-sum fixture, the incoming masks {0,1}, {0,2} and outgoing masks {0,1}, {1,2} give **all three singleton intersections**. Every one of the four output pairs belongs to a rectangle; nevertheless all three original vertices are necessary if we only delete vertices. Replacing the cut by one vertex is legal only because no prefix/suffix pair would be added; it does change the internal witness.

For an unbounded family, take w ports; choose k with w/2<k≤w. Name a separate prefix and suffix for each k-subset of the ports, with that subset as its mask. Every prefix/suffix pair is accepted. The smallest intersection size is 2k−w and every subset of that size occurs: partition its complement in two parts of size w−k, and add one part to each mask. Therefore the exact number of old ports needed is w−(2k−w)+1=2(w−k)+1. For k=w−1 this is three regardless of w; for k=(w+1)/2 and odd w it is all w, even though a single new vertex always suffices.

These are literal one-fold absolute-difference fixtures, not just abstract Boolean products. Give the k-subsets distinct labels u,v from 1 through binomial(w,k). For every port s in both named subsets use the positive triple (M+s−u,M+s,M+s+v), with M larger than all labels. The cut after reading the middle integer, just after emitting u, retains s; the second output is v. This uses model languages, not prime completions. It identifies an exact elimination rule for a residual compiler, but does not lower the two-anchor wheel cutoff.

The replay compares pointed and exhaustive intersections at 20,000 cuts and checks the miniature Riemann seam. In 11,471 of these synthetic instances ordinary unpointed pruning incorrectly enlarged the feasible deletion family.

```js
console.log((()=>{
let seed=1507215,R=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%n;};
const min=a=>[...new Set(a.filter(Boolean))].filter(x=>!a.some(y=>y&&x!==y&&(x&y)===y)).sort((a,b)=>a-b);
let cases=0, lost=0;
function solve(P,Q,w,mode){
 const E=mode===0 ? min(P.flatMap(p=>Q.map(q=>p&q))) :
 mode===1 ? min(Array.from({length:w},(_,j)=>min(P.filter(p=>p>>j&1)).flatMap(p=>min(Q.filter(q=>q>>j&1)).map(q=>p&q))).flat()) :
 min(min(P).flatMap(p=>min(Q).map(q=>p&q)));
 return [E,Array.from({length:1<<w},(_,s)=>E.every(e=>s&e)?s:-1).filter(s=>s>=0)];
}
for(let i=0;i<20000;i++){const w=2+i%6;const arr=()=>Array.from({length:1+R(23)},()=>1+R((1<<w)-1));const p=arr(),q=arr(),a=solve(p,q,w,0),b=solve(p,q,w,1),c=solve(p,q,w,2);if(JSON.stringify(a)!==JSON.stringify(b))throw Error(i);if(a[1].length!==c[1].length)lost++;cases++;}
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
const star=[];for(let w=3;w<=9;w++){let P=Array.from({length:w},(_,j)=>((1<<w)-1)^(1<<j));const [e,s]=solve(P,P,w,1);star.push([w,e.length,Math.min(...s.map(pop))]);}
return {cases,unpointedWrong:lost,star,riemann:solve([3,5],[3,6],3,1),failure:solve([1,3],[2,3],2,2)};
})())
```
