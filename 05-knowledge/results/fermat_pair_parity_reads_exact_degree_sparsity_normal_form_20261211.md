# Pair-parity read budgets are exactly degree-bounded sparse packing

Session 298, 2026-12-11. The [distance-two path-cover theorem](https://github.com/eliottcassidy2000/math/blob/d262db7314b1c152c95229faebe5bd76f9dcf1b8/05-knowledge/results/lagrange_pair_read_path_cover_and_petersen_gap_20261211.md) and the [tree packing law](https://github.com/eliottcassidy2000/math/commit/d1551ee858a9498e06556d9a45b91b3f54372a74) have a common extension. For an arbitrary allowed pair graph, the sensor degrees can all be made exactly the requested distance without increasing the number of reads. This gives an exact sparse-packing formula, localizes the hard constraints to blocks, and gives a single description for all cactus panels. This is for fixed binary singleton/pair parity reads, with repetitions, not adaptive trajectories.

Let \(G\) be the graph of allowed pairs on \(n\) sensors. A singleton is an edge to the reference vertex \(0\). The Hamming weight of a difference supported on \(S\subseteq V(G)\) is the total augmented edge weight crossing \(S\). Thus distance \(D\) means all such nonempty cuts have capacity at least \(D\).

**Theorem.** With nonnegative integer pair weights \(w_e\), let \(B_G(D)\) be the maximum of \(w(E(G))\) subject to
\[
d_w(v)\le D,\qquad
w(E(G[S]))\le \left\lfloor D(|S|-1)/2\right\rfloor
\quad\text{for every nonempty }S\subseteq V(G).
\]
Then the exact minimum number of reads is \(nD-B_G(D)\). At the optimum, the singleton count at \(v\) can be taken to be exactly \(D-d_w(v)\).

## Uncross the tight cuts at an overfull sensor

Begin with any feasible bank. Suppose \(v\ne0\) has augmented degree greater than \(D\). If some tight sensor cut contains \(v\), take the intersection \(K_v\) of all such tight cuts, always using the side not containing 0. By submodularity the intersection of two cuts in this family is tight: their intersection contains \(v\), their union excludes 0, and each has capacity at least \(D\). Thus \(K_v\) is tight.

Some read edge \(vu\) has \(u\in K_v\): otherwise the whole degree of \(v\) crosses \(K_v\), which contradicts tightness. Replace one copy of \(vu\) by the allowed singleton \(0u\). This leaves the degree of \(u\) unchanged, lowers the degree of \(v\) by one, and increases the free reference degree. It loses one unit only on cuts that contain \(v\) but not \(u\). None of those cuts is tight, by the definition of \(K_v\). No other cut loses capacity.

If no tight cut contains \(v\), replace any incident pair by the singleton at its other endpoint. If \(v\) has no pair then delete one of its singleton reads. These moves are also safe. Repeat until each sensor degree is exactly \(D\). The procedure terminates because each move reduces the sum of the sensor degrees, and it never increases the budget.

In this normal form a nonempty cut \(S\) has capacity \(D|S|-2w(E(G[S]))\). The singleton count is the degree deficit from \(D\); the budget is \(nD-w(E(G))\). This proves both directions. The same argument for fractional weights uses a minimum-sensor-degree choice among cost-minimizing banks and a small positive transfer up to the minimum slack; omit the floor in the packing inequalities.

For \(D=2q\) the edge constraints are exactly the [Nash–Williams arboricity constraints](https://doi.org/10.1112/jlms/s1-39.1.12) for a multiset of pair reads to split into \(q\) forests. The additional constraint bounds the **total** degree across forests by \(2q\), not each forest's degree by two. At \(q=1\) the forest is a vertex-disjoint union of paths, giving \(B_G(2)=n-P(G)\). At \(q>1\) the forests need not be paths; forcing them to be paths would incorrectly rule out the Petersen savings.

## Blocks and cactus panels

It is enough to test the subset packing inequalities within individual biconnected blocks (bridge edges count as blocks). Distinct blocks meet only at articulation vertices in a block-cut tree. For each nonempty \(S\), the nonempty sets \(S\cap V(B)\) still have acyclic intersections, so
\[
\sum_{B:S\cap V(B)\ne\varnothing} (|S\cap V(B)|-1)\le |S|-1.
\]
Every induced pair edge lies in one block. Sum the block inequalities, using that a sum of floors is at most the floor of the sum. Degrees alone still couple the blocks.

For a cactus (each non-bridge block is a cycle) this gives a small exact formulation: put \(q=\lfloor D/2\rfloor\), cap *each edge* by \(q\), each vertex by \(D\), and for every cycle \(C\) impose \(w(E(C))\le\lfloor D(|C|-1)/2\rfloor\). Inside a cycle the only induced subset containing the full cycle is its entire vertex set; every proper subset is a forest and obeys the constraint from the edge caps. This is sufficient as well as necessary. A block-tree dynamic program can optimize it with integer states \(0,\ldots,D\) for the incident weight passed at an articulation. For a cycle block, enumerate the two weights meeting its parent articulation; scan the other vertices with state equal to the preceding edge weight and running cycle total. Combine child values with a degree-budget knapsack at each articulation. This is polynomial in \(n,D\) and linear in \(n\) at each fixed \(D\) if cycle totals above the cap are handled by carrying the capped **deficit from the all-\(q\) total**: one only needs to track that the deficit is at least \(q\) for even \(D\), and at least \(\max(0,q-\lfloor(|C|-1)/2\rfloor)\) for odd \(D\).

For a bouquet of \(t\ge2\) simple cycles meeting at one sensor and no other overlap, the answer for \(D\ge2\) simplifies to
\[
L_G(D)=(n-1)(D-q)+tq .
\]
On a petal of length \(\ell\), its \(\ell-2\) noncentral edges can all be set to \(q\). A central allocation of \(s\) units raises its total by \(s\) until capacity \(\min(2q,\lfloor D(\ell-1)/2\rfloor-q(\ell-2))\); peripheral degrees are safe by the edge cap. For two or more petals these capacities sum to at least \(D\), so all \(D\) central units can be used. This proves the formula and shows exactly where the articulation couples otherwise independent cycle budgets.

A pendant path extension is also immediate in every graph: when a new sensor is attached to an existing sensor leaf, the only new pair can have weight \(q\). An optimum on the old graph has at most \(q\) pair weight at its leaf; assigning the new edge weight \(q\) therefore fits both degree caps and adds only a bridge block. Each such bit costs exactly \(D-q=\lceil D/2\rceil\), without assumptions on the rest of the graph.

## Replay

The script compares unrestricted and normal-form searches on every three-sensor graph for distances 1–4, normalizes 300 feasible banks directly while rechecking all cuts, and tests 30 bouquet cases.

~~~js
const sum=x=>x.reduce((a,b)=>a+b,0);
function cuts(n,E,w){
 return Array.from({length:1<<n},(_,s)=>sum(E.map(([i,j],k)=>((((s>>i)^(s>>j))&1)?w[k]:0))));
}
function trim(n,E,w,D){
 const where=new Map(E.map(([i,j],k)=>[i+":"+j,k]));w=w.slice();
 for(;;){
  const C=cuts(n,E,w),v=Array.from({length:n},(_,i)=>i).find(i=>C[1<<i]>D);
  if(v===undefined)return w;
  let I=(1<<n)-1,has=false;
  for(let s=1;s<C.length;s++)if(C[s]===D&&s>>v&1){I&=s;has=true;}
  let changed=false;
  for(let k=0;k<E.length;k++)if(w[k]){
   const [a,b]=E[k],u=a===v?b:b===v?a:-1;
   if(u>=0&&u<n&&I>>u&1){w[k]--;w[where.get(u+":"+n)]++;changed=true;break;}
  }
  if(!changed){
   if(has)throw Error("tight core");
   w[where.get(v+":"+n)]--;
  }
  if(cuts(n,E,w).slice(1).some(c=>c<D))throw Error("bad lift");
 }
}
function brute(n,P,D,packed){
 const E=packed?P:[...P,...Array.from({length:n},(_,i)=>[i,n])],w=Array(E.length).fill(0),Z=1<<n;
 const f=E.map(([i,j])=>Array.from({length:Z-1},(_,b)=>b+1).filter(s=>packed?(s>>i&1)&&(s>>j&1):((s>>i)^(s>>j))&1));
 const V=new Int32Array(Z);
 const pop=new Uint8Array(Z);for(let s=1;s<Z;s++)pop[s]=pop[s>>1]+(s&1);
 let ans=packed?0:n*D;const max=packed?Math.floor(D/2):D;
 function rec(j,c){
  if(!packed&&c>=ans)return;
  if(j===E.length){if(packed)ans=Math.max(ans,c);else if(V.slice(1).every(x=>x>=D))ans=c;return;}
  for(let k=0;k<=max;k++){
   if(packed&&f[j].some(s=>V[s]>Math.floor(D*(pop[s]-1)/2)))break;
   if(packed&&E[j].some(v=>sum(E.slice(0,j+1).map(([a,b],i)=>a===v||b===v?w[i]:0))>D))break;
   w[j]=k;rec(j+1,c+k);
   if(k<max){
    w[j]=k+1;
    for(const s of f[j])V[s]++;
   }
  }
  for(const s of f[j])V[s]-=w[j];w[j]=0;
 }
 rec(0,0);return packed?n*D-ans:ans;
}
let exact=0, lifts=0, bouquets=0,x=11;
function rng(){x=(Math.imul(1664525,x)+1013904223)>>>0;return x;}
for(let mask=0;mask<8;mask++){
 const P=[[0,1],[0,2],[1,2]].filter((_,i)=>mask>>i&1);
 for(let D=1;D<=4;D++){if(brute(3,P,D,false)!==brute(3,P,D,true))throw Error("exact");exact++;}
}
for(let i=0;i<300;i++){
 const n=3+rng()%5,D=1+rng()%7,P=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(rng()%4)P.push([a,b]);
 const E=[...P,...Array.from({length:n},(_,i)=>[i,n])],w=E.map((_,i)=>(i<P.length?0:D)+rng()%5);
 const z=trim(n,E,w,D),C=cuts(n,E,z);
 if(C.slice(1).some(v=>v<D)||sum(z)>sum(w)||E.some((_,i)=>i>=P.length&&C[1<<(i-P.length)]!==D))throw Error("lift");
 lifts++;
}
for(const lengths of [[3],[4],[5],[3,3],[3,4],[3,3,3]]){
 let n=1,P=[];for(const l of lengths){let w=[0,...Array.from({length:l-1},()=>n++)];for(let k=0;k<l;k++)P.push([w[k],w[(k+1)%l]]);}
 for(let D=1;D<=5;D++){
  const q=Math.floor(D/2);
  const B=q*sum(lengths.map(l=>l-2))+Math.min(D,sum(lengths.map(l=>Math.min(2*q,Math.floor(D*(l-1)/2)-q*(l-2)))));
  if(brute(n,P,D,true)!==n*D-B)throw Error("bouquet");bouquets++;
 }
}
console.log({exact,lifts,bouquets});
~~~
