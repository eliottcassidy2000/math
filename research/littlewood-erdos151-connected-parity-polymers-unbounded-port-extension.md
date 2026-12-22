# Erdős #151: connected parity polymers remove the separation hypothesis, and a simultaneous pinned-port gate

**Proved sufficient conditions, not unrestricted #151.** This strengthens the [negative-fugacity cycle-code gate](littlewood-erdos151-odd-cycle-fugacity-parity-code-ternary-gate.md): no odd-cycle separation, no degree bound, and no restriction on the number of marked boundary ports is needed in the criterion below. The tradeoff is to enumerate connected parity subgraphs rather than just simple cycles.

## Exact marked expansion

Keep the triangle/physical-edge incidence graph B. Pin any set P of variable nodes to signs s_v, leaving other physical-edge signs uniform. Every triangle factor contributes either no incidence or a pair of its incidences, with coefficient -1/3 for the pair after factoring out 3/4. An incidence subset F survives if every unpinned variable has even degree in F. At a marked variable v no degree condition is imposed, and its contribution is s_v^deg_F(v). Therefore the conditional probability of a legal palette is

    (3/4)^t sum_F (-1/3)^(number of active triangles in F)
                       product_(v in P) s_v^deg_F(v).

This is exact even at arbitrary degree on the variable shore. In particular the marks may have several occurrences, not only one.

A polymer is a nonempty connected admissible incidence subset; its size l is the number of active triangle factors. Each selected subset decomposes uniquely into vertex-disjoint polymers. Conversely a collection of vertex-disjoint polymers is a legal selection in this expansion. The magnitude of each activity is 3^(-l), and its sign is (-1)^l times its boundary sign product. For a specified assignment, condition on the collection of *positive* polymers; their activities are positive. The remaining sum is the negative hard-core polynomial for the negative polymers disjoint from that collection. Thus, by the deletion recurrence in the previous note, if 0<x_C<1 is assigned to a list of polymers that includes every potentially negative polymer, and

    3^(-l(C)) <= x_C product_(D distinct from C meeting C)(1-x_D)

on this list, the conditional probability is positive FOR EVERY pin assignment. This is not a heuristic absolute cluster expansion: the induction establishes positivity on every induced sublist, and the positive-polymer collection can be empty. A given polymer need not have the same sign in all boundary assignments. The list is exactly those with odd l and empty odd boundary, or with any nonempty odd boundary. No even-boundary even-l polymer need be included.

## Two explicit load bounds

Sharing a triangle factor implies sharing a variable, because both choose two of its three incidence slots. Suppress the active triangle factors inside one connected polymer: it is a connected graph with l edges on variable nodes. Hence there are at most l+1 variable nodes. If its boundary is empty, it is Eulerian and has at most l variables.

In a K4-free host, an odd simple incidence cycle has at least 10 incidence edges. If an Eulerian polymer has odd l, its cycle decomposition contains an odd simple incidence cycle, so l>=5. With no pins, if each physical edge participates in at most **18 connected odd Eulerian polymers**, choose x_C=(2/5)^l. Since every such polymer meets at most 17l others, the same inequality [(2/5)(1-(2/5)^5)^17]^l > (1/3)^l proves the conjectured safe-set bound. This now works for odd cycles crossing other cycles, including high-degree common variables; the list must include their connected unions.

For arbitrary pins, suppose every potentially negative polymer has l>=5, and every physical edge belongs to at most **15 potentially negative connected polymers**. Then a polymer meets at most 14(l+1) <= 17l others. The same rational inequality proves an extension for EVERY simultaneous assignment, regardless of how many ports were pinned or what their incidence degrees are. The size assumption follows, for instance, from a K4-free host and pairwise distances at least ten between distinct marked variable nodes in B: a nonempty odd boundary contains at least two distinct marks, joined in the polymer by a path of length at most 2l. A zero boundary and odd l has an odd cycle. One can also bypass the raw counts by verifying the displayed weighted neighbor-products directly, which discounts long connected polymers.

This yields a patch theorem complementary to [the two-port seam rule](erdos151-thin-patch-crowded-seam-two-core.md): partition all physical triangles into patches. In each patch take all its shared physical edges as marked variables, with their actual incidence multiplicities. If each patch satisfies the pinned criterion, assign all the shared variables arbitrarily, then complete the patches independently. The union is legal, and free edges are made red. No two-port or seam-network tree assumption is needed. This does not claim every sealed light tree passes the distance hypothesis.

One can make a similar potentially-negative-polymer list for the signed mixed-arity NAE clauses after light-dual elimination: select an even nonempty subset at each active normalized clause, with magnitude 1/(2^(k-1)-1), and multiply literal signs. Charge intersections at both variable and factor nodes there (two selected subsets of a long factor can be disjoint). The same hard-core ratio criterion proves feasibility when it passes, but the displayed numerical thresholds refer only to physical triangles.

## A physical figure-eight control of the new feature

Take the cone over C5 and C4 sharing one vertex. It is K4-free, has 17 physical edges, nine triangles; its shared spoke has four incidences. The five-cycle and four-cycle in B share that spoke and are edge-disjoint, so the preceding separation gate does NOT apply. The connected negative Eulerian polymers are exactly the five-cycle and the full figure-eight, with maximum local load two. The exact normalized palette sum is

    1 + 3^(-4) - 3^(-5) - 3^(-9) = (1+3^(-4))(1-3^(-5)).

There are 9922 palettes. Pinning spoke variables 1 and 5 (zero-indexed in the replay) gives counts (2773,2188,2188,2773); the conditional expansion is exact even when the simple sufficient distance threshold does not apply. The cone is already easy to color, so this is a strict example for the method's scope, not a formerly unresolved graph.

## Exact relation to three recovered mechanisms

- [December marked fourth-slot transfer](../05-knowledge/results/three_plus_one_marked_boundary_transfer_20261208.md): the three quadratic sign characters of the apex quotient are precisely the same three-character NAE polynomial after normalization. Here products are transported across literal physical incidence names.
- [October Collatz signed-terminal mesh](../05-knowledge/results/collatz_terminal_mesh_20261015a.md): unresolved endpoints retain their signs and signed charges combine at collisions; the conditional code now carries the analogous entire odd-boundary monomial rather than assuming those terminals are random.
- [July septimal clock THM-2418](../01-canon/theorems/THM-2418-alternating-base-thirteen-septimal-carry-matrix-and-rank-one-boundary.md): actual phase attenuation survives unweighted averaging but can collapse with a source mark. In the present formula the exact magnitude is 3^(-l), and the weighted neighbor product controls rather than discards the marked interaction.

This also complements the current eight-state frozen-link endpoint algebra: instead of compressing to two-terminal feasibility, the new test can guarantee all boundary assignments simultaneously, even at a multiport patch with high book counts. The unresolved question is to bound the connected negative-polymer load for actual bad hosts, or to bypass palettes by constructing safe sets directly. There is no global #151 proof here.

## Standalone exact replay
```js

function census(m,T,P=[]){
 const pin=P.reduce((s,v)=>s|1<<v,0),tm=T.map(t=>t.reduce((s,j)=>s|1<<j,0));
 const loads=Array(m).fill(0),polys=[],A=Array(T.length+1).fill(0),hist=Array(1<<P.length).fill(0),pred=Array(1<<P.length).fill(0n);
 for(let b=0;b<1<<m;b++)if(tm.every(s=>(b&s)!==0&&(b&s)!==s)){let p=0;P.forEach((v,i)=>{if(b>>v&1)p|=1<<i});hist[p]++}
 let sel=[];
 function go(i,b,k){if(i===T.length){
   if(b&~pin)return;
   if(!k)return add(k,b);
   add(k,b);
   let U=sel.reduce((s,x)=>s|x,0),reached=sel[0],prev=0;
   while(prev!==reached){prev=reached;for(let x of sel)if(x&reached)reached|=x}
   if(reached===U&&(b||(k&1))){polys.push({l:k,U,b});for(let j=0;j<m;j++)if(U>>j&1)loads[j]++}
   if(!b)A[k]++;return;
  }
  go(i+1,b,k);for(let j of T[i]){let x=tm[i]^(1<<j);sel.push(x);go(i+1,b^x,k+1);sel.pop()}
 }
 function add(k,b){for(let p=0;p<pred.length;p++){let s=(-1n)**BigInt(k)*3n**BigInt(T.length-k);P.forEach((v,i)=>{if((b>>v&1)&&!(p>>i&1))s=-s});pred[p]+=s;}}
 go(0,0,0);A[0]=1;
 for(let p=0;p<hist.length;p++)if(BigInt(hist[p])*4n**BigInt(T.length)!==2n**BigInt(m-P.length)*pred[p])throw Error("bad");
 return {A,hist,polys,loads}
}
function cone(cycles){
 let n=1,E=[];for(let l of cycles){let B=[0];for(let i=1;i<l;i++)B.push(n++);for(let i=0;i<l;i++)E.push([B[i],B[(i+1)%l]])}
 return {m:n+E.length,T:E.map(([a,b],i)=>[a,b,n+i])}
}
const F=cone([5,4]),R=census(F.m,F.T);if(R.polys.length!==2)throw Error("figure eight");
const F2=cone([5,4]);const Q=census(F2.m,F2.T,[1,5]); 
console.log({figureEight:R,pinned:{hist:Q.hist,negative:Q.polys.length,maxLoad:Math.max(...Q.loads)}});

```
