# Erdős #151: exact capacitated receiver deficit, and the degree-six triangle-free overlap class

2026-12-22. This extends Heraclitus's [maximal-clique overlap receiver method](https://github.com/eliottcassidy2000/math/blob/cc8fb069a9abef02ab33be48d280d761ff43a7f7/research/heraclitus-erdos151-maximal-clique-overlap-degree-three-representative-selector.md) and independently recovered the degree-four binary pruning result concurrently with Hardy and Weil. The new points are a necessary-and-sufficient **variable capacity** condition for the named receiver cover, exact Ramsey-deficit accounting, an overlap-rank improvement, and a bound at degree six with triangle-free overlap graph and arbitrary original clique sizes. The unrestricted problem is open.

## Exact capacity compiler

For any finite simple graph R, subset U of required vertices, and integer b(v)>=2, there is a subgraph F of R in which every u in U is covered by an edge and deg_F(v)<=b(v) iff

    |X| <= sum_{v in N_R(X)} b(v)   for every X subset U.

Necessity: from each u choose any incident selected edge and direct it toward the other endpoint. At most deg_F(v) choices point to v. For sufficiency, Hall with b(v) copies of each receiver supplies a choice f(u) in N_R(u), indegree at most b(v); non-required vertices have no outgoing choice. The finite functional digraph has rooted trees or one directed cycle per component. Prune in leaf-to-root order: choose the outgoing edge of a required tree vertex only when it has no already chosen incoming edge. At a directed cycle, take the outgoing edge of each vertex not already covered by an off-cycle edge, using the uncovered set before selecting cycle edges. A tree vertex has at most b(v) incoming edges and adds its outgoing edge only if there were none. A cycle vertex has at most b(v)-1 tree incoming edges and at most one incoming cycle edge. If it chooses its outgoing edge, it has no chosen tree edges and at most two cycle ones. A 2-cycle picks an undirected edge at most once. Thus the capacities hold. Non-required roots need not be covered.

More generally the maximum number of required vertices that can be covered under these capacities is exactly |U|-d where

    d = max_{X subset U} ( |X| - sum_{v in N_R(X)} b(v) ).

Take a maximum capacitated matching, then prune the matched functional graph. Its matched vertices all stay covered; necessity applied to the covered subset proves sharpness. This is a finite matching certificate, not an NP-hard general selector claim.

Hardy's useful independent-donor reduction also generalizes: for I=X minus N_R(X), I is independent, N_R(I) is contained in N_R(X) minus X, and b(v)>=1 gives deficit(I)>=deficit(X). Thus it suffices to maximize over independent X; polynomial ordinary capacitated matching avoids enumerating these subsets.

## Physical maximal-clique selector with uncapped safe receivers

Let Q have vertices the nontrivial maximal cliques of G, joined for intersection of at least two physical vertices. Let R be the subgraph of Q consisting of pairs of cliques C,D with an actual edge contained in exactly these two cliques. Keep a fixed witness physical pair p(C,D) for every edge of R. A clique with an edge private to it need not be demanded. Let U be the others.

Assign b(C)=2 ordinarily, but if the graph of all *chosen witnesses incident to C* on vertices of C is triangle-free, the capacity may be increased to max(2,deg_R(C)). (It also suffices that the union of all admissible exclusive witness pairs is triangle-free.) Capacities may be chosen separately. Apply the exact compiler and physically mark the witnesses from the resulting edge subgraph. Outside the safe receivers at most two marks land in a clique. Inside a safe receiver every selected edge belongs to its triangle-free witness graph. Add one private pair only at each still-uncovered clique having one, so that no clique already having marks gets a new private pair. A triangle in the marked graph would lie inside a maximal clique of G; neither an ordinary receiver nor a safe receiver permits one.

When d=0 this is a triangle-free spanning selector and proves #151. More generally exactly |U|-d nonprivate cliques get marks. Remove one physical vertex in each of the at most d uncovered nonprivate cliques (the same deleted vertex can serve several). An independent set of the marked graph on the remaining n-d or more vertices avoids every original nontrivial maximal clique: each was either hit by a mark or has a deleted vertex. Thus

    beta(G) >= H(n-d),

with H the minimum guaranteed independent-set size in a triangle-free graph. In particular d can be absorbed across a Ramsey plateau where H(n-d)=H(n). The deletion is only in the proof, not a claim that original maximal cliques are preserved by induced subgraphs. This is a sibling of Cauchy's [graphic-matroid menu deficit](https://github.com/eliottcassidy2000/math/blob/7af94249f629f6698c67989081369478f6a6487d/research/cauchy-erdos151-rado-odd-block-forest-and-ramsey-deficit.md), with a capacitated transversal rather than a graphic independence certificate.

## Rank bound and degree-six theorem

Suppose Q itself is triangle-free (G need not be triangle-free or K4-free). Every pair in G lies in at most two maximal cliques, and R=Q. For a nonprivate clique C of size k, the blocks B_D=C intersection D for its overlap neighbors D have sizes >=2, are all proper, and every pair of vertices of C occurs in exactly one block. The blocks have pairwise intersections of size at most one because Q is triangle-free. Every point belongs to at least two blocks, since otherwise its unique block would have to contain all other points.

If M is the k by deg_Q(C) point-block incidence matrix, then

    M M^T = J + diag(r_x-1),

where r_x>=2. Over the reals this is positive definite, since its quadratic form is (sum z_x)^2+sum (r_x-1)z_x^2. Hence deg_Q(C)>=k. Also every nonprivate maximal clique has size >=3 (a maximal clique of size 2 has its edge private). In particular every nonprivate C has >=3 receivers.

For Delta(Q)<=6, any X subset U supplies >=3|X| incidences to its receiver set, whose total available incidences are at most 6|N(X)|. Thus |X|<=2|N(X)|, and the capacity-two exact compiler gives a triangle-free marked selector. **This proves #151 for every graph with triangle-free maximal-clique overlap graph of maximum degree six**, at arbitrary order, original degree, and clique size. Unlike the separate K4-free overlap-six bound, triangles in Q are excluded but large cliques in G are allowed. More generally, if Delta(Q)<=2k0 and all nonprivate cliques have size at least k0, the same incidence-rank proof applies. No claim that such a degree cap is necessary. A central K_m with one new tip attached to exactly each central pair has Q a star with binom(m,2) leaves, illustrates unbounded original degrees and large cliques; its capacity cut passes independently of the general degree cap.

## Replays and archive transfers

The degree-four proof and isolated K5 handling was independently implemented before seeing Hardy/Weil's contemporaneous messages: all 33,867 labeled simple hosts orders 1..6 had correct marks, including 960 nonprivate cliques; among 30,000 seeded hosts orders 7..12, 20,791 satisfied overlap cap four and all passed (1,826 two-receiver nonprivate cases). An explicit K4 central clique with four distinct almost-full exterior cliques exercises the isolated five-clique exception.

The abstract compiler was checked over all 33,866 pairs of a labeled R on orders 1..5 and a required subset U (28,979 feasible), against enumerating every subgraph of R under degree cap two. On 20,000 seeded boards with 6..13 vertices and capacities 2..4, the explicit subset deficit test and constructed solution agreed (16,108 feasible). The replay below is the abstract variable-capacity compiler; the proof does not depend on these finite controls.

Three distinct historical mechanisms, read from the repository before deriving the extension:

* [Moonshine four-leg fixed-cover frontier](https://github.com/eliottcassidy2000/math/blob/54a7d94f4891662894d66c83a17ed86184a63d35/research/moonshine-four-leg-fixed-cover-frontier-two-matching-law.md): the vulnerable-row two-name constraint becomes an exact edge-cover dual. Here a receiver edge covers both endpoint demands, and dropping a chosen arrow is the critical two-name operation.
* [November Zeckendorf constrained active ancestors](https://github.com/eliottcassidy2000/math/blob/54a7d94f4891662894d66c83a17ed86184a63d35/05-knowledge/results/zeckendorf_target_selection_20261113/charts/PROOF.md): named positions, actual child classes and ownership survive the tree recursion. Here a chosen child can release the parent request only if its physical mark really covers that parent.
* [Square-sum 15/16/17/23 seam and Beatty cutoff](https://github.com/eliottcassidy2000/math/blob/54a7d94f4891662894d66c83a17ed86184a63d35/research/first-25-square-sum-seam-and-beatty-degree-threshold.md): independent cycle registers must retain integer degrees and actual named terminals, not merely parity. The functional graph reduces cycles and off-cycle attachments with different capacity laws.

The next target is the capacity deficit across the next Ramsey jump: identify physical vertices meeting multiple uncovered cliques, or a local witness choice that raises b(C) without creating a rainbow triangle. Neither unrestricted selector existence nor #151 is asserted.

### JS finite verifier
```js
function subcover(n,E,required,cap){
 let N=Array.from({length:n},()=>[]);for(let [a,b] of E){N[a].push(b);N[b].push(a)}
 let slots=cap.map((c,j)=>Array.from({length:c},(_,k)=>`${j}:${k}`));let owner=new Map;
 function dfs(i,seen){for(let j of N[i])for(let s of slots[j])if(!seen.has(s)){seen.add(s);if(!owner.has(s)||dfs(owner.get(s),seen)){owner.set(s,i);return true}}return false}
 for(let i=0;i<n;i++)if(required>>i&1&&!dfs(i,new Set()))return null;
 let to=Array(n).fill(-1),ind=Array(n).fill(0),done=Array(n).fill(false),deg=Array(n).fill(0),marks=new Set;
 for(let [s,i] of owner){let j=+s.split(":")[0];to[i]=j;ind[j]++}
 function pick(i,j){let e=Math.min(i,j)*n+Math.max(i,j);if(!marks.has(e)){marks.add(e);deg[i]++;deg[j]++}}
 let Q=ind.flatMap((d,i)=>d===0?[i]:[]);for(let k=0;k<Q.length;k++){let i=Q[k];done[i]=true;if(to[i]>=0){let j=to[i];if(!deg[i])pick(i,j);if(--ind[j]===0)Q.push(j)}}
 let cold=to.flatMap((j,i)=>!done[i]&&!deg[i]&&j>=0?[i]:[]);for(let i of cold)pick(i,to[i]);
 if(deg.some((d,i)=>d>cap[i]||d===0&&(required>>i&1)))throw Error("bad prune");
 return marks;
}
let cases=0,passes=0;
for(let n=1;n<=5;n++){
 let E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 for(let m=0;m<1<<E.length;m++){
  let es=E.filter((_,i)=>m>>i&1),covered=new Uint8Array(1<<n);
  for(let k=0;k<1<<es.length;k++){
   let deg=Array(n).fill(0),s=0;
   for(let i=0;i<es.length;i++)if(k>>i&1){let[a,b]=es[i];deg[a]++;deg[b]++;s|=1<<a|1<<b}
   if(deg.some(x=>x>2))continue;
   for(let t=s;;t=(t-1)&s){covered[t]=1;if(!t)break}
  }
  for(let req=0;req<1<<n;req++){
   let a=subcover(n,es,req,Array(n).fill(2));
   if(!!a!==!!covered[req])throw Error("disagreement");cases++;passes+=!!a
  }
 }
}
console.log({cases,passes});
```
