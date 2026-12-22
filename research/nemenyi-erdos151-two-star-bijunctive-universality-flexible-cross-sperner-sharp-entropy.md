# Erdős #151: exact arbitrary frozen two-star port-bank universality and flexible entropy thresholds

2026-12-22. In the two-endpoint extension problem, deletion of uv's endpoints leaves a fixed valid edge coloring. The common neighbors are independent in a K4-free host. We characterize exactly which port-color banks can ever arise without a maximum-degree cap, and sharpen the entropy cutoff when each port individually remains flexible. This is a local extension obstruction, not a counterexample to #151 or to the degree-nine theorem.

## 1. Bijunctive banks are exactly realizable

For one deleted endpoint u, a frozen edge ab of color c in its reduced link forbids the assignment x_a=x_b=c to its star spokes. This is a binary clause. Eliminating nonport coordinates therefore yields a relation X on the p common ports closed under coordinatewise majority: any three satisfying assignments have a majority satisfying every clause, and projection preserves majority. Such relations are called bijunctive. Conversely every majority-closed Boolean relation is defined by unary and binary forbidden patterns. A quick proof: if a proposed vector z has every one-/two-coordinate restriction in the relation's projection, build successively longer matching restrictions by induction. At length at least three, use three witnesses each matching all but one of three distinct positions and take their coordinatewise majority. This matches the entire restriction. The empty relation can be represented by contradictory units.

**Realization theorem.** For any two bijunctive relations X,Y on p bits, there is a finite K4-free graph with a p-page edge uv and a valid frozen coloring of G minus {u,v}, with these exact two feasible port banks. In particular they need not share any additional geometric constraints once degree is unbounded.

Proof: common ports are independent. For each forbidden pair (x_i=a,x_j=b) at one endpoint, make a private simple path between its two ports in that endpoint's reduced link, with alternating frozen edge colors starting a and ending b. Use length two if a differs from b and length three if equal (no direct port edge). The implication chain starts from x_i=a, forcing the successive internal star bits opposite to the last frozen edge color, and forbids exactly x_j=b. If at least one endpoint avoids its forbidden bit, extend from the other end or choose alternating internal colors; no extra relation is imposed. A forbidden unary bit a is represented by a private 5-cycle through its port with alternating edge colors a,1-a,a,1-a,a: when x_i=a the propagation contradicts the last edge, otherwise the path complement choices extend. Use distinct internal sites for every clause, all adjacent only to their own deleted endpoint (and the path edges), with no extra edges. The two families of internal vertices are disjoint. The frozen graph outside u,v is triangle-free: subdivided pairs of length at least two with disjoint interiors, plus private length-five unit cycles. A K4 cannot involve both u,v since ports independent, one root since its reduced link triangle-free, or no root since the frozen graph triangle-free. Each bank is exactly its desired relation. The construction is linear in the number of forbidden patterns. A fixed-sign seam is also decidable directly by two-SAT: adjoin either all clauses not(x_i=y_i=0) or all not(x_i=y_i=1) to the separate bank formulas, and try both signs. No counting or phase normalization needed.

## 2. Flexible cross-Sperner product: exact all p
A seam fails iff every x in X,y in Y shares a 1 and a 0. Equivalently X and the complements of Y are cross-Sperner. The [Gerbner, Lemons, Palmer, Patkos, Szecsi product bound](https://arxiv.org/abs/1104.3988) gives |X||Y| <= 4^(p-2). Suppose both banks nonempty and every coordinate attains both signs in EACH bank (full individual flexibility).

- p<=3: impossible to fail, since a vector of weight 0 or 1 in one bank either permits a seam immediately or forces a fixed 1 at a coordinate of the other; by complement the same holds for weight p or p-1. Therefore every word in either failing bank would have weight 2 through p-2.
- p=4: exact maximum product 9. All words have weight 2. Opposite complements cannot occur across X,Y, so X and the complements of Y are disjoint among the six two-subsets. Thus |X|+|Y|<=6, product<=9. Equality for X={3,6,9}, Y={3,5,10} in low-bit-first mask notation. Both are individually flexible and majority-closed (the majority of all three is 3). The realization theorem gives a physical frozen witness.
- p=5: exact maximum 36, even without the majority-closure restriction. There are exactly 20 admissible words of weight 2 or 3. Enumerate all 2^20-1 nonempty subsets X of these words, retaining flexible X. Its largest potentially incompatible family Y is the set of all admissible y sharing both bits with every X word. If that largest Y is not flexible no subset can be. Otherwise its cardinality gives an upper bound on every feasible Y. Exact replay below gives 36. Equality is attained by X=Y defined by at least two 1s on coordinates {1,2,3}, at most one 1 on {3,4,5}. These two overlapping ternary majority gates have six assignments (3 at each value of the shared bit), are 2-CNF and are flexible.
- p>=6: the original product bound is exactly attained even with full flexibility. On disjoint triples {1,2,3},{4,5,6} require a majority of 1s on the first and a majority of 0s on the second; take X=Y and leave all other bits free. These are two independent ternary majority constraints, each 2-CNF (three pair clauses). Every pair shares a 1 on the first triple and 0 on the second; every coordinate flexible. Each bank has 16*2^(p-6) words, product 4^(p-2). At p=6 the physical compilation uses six length-three paths per side, 12 auxiliaries per side, 32 vertices overall, 73 edges (36 root-star edges +36 frozen path edges +uv), and 42 triangles (18 per reduced star plus six common pages). It attains 256 without a single forced port.

Thus the sharp flexible cutoff sequence for p=1,... is 0,0,0,9,36,256,1024,...; for p<=3 zero denotes no nonempty failing flexible rectangle. In particular four-port banks of size four each and full individual flexibility always merge (product16>9), and at p5 any product>36 merges. At p6, individual flexibility alone does not improve the general entropy bound. These are sharp among physically realizable K4-free frozen seam charts, not a statement about minimal selector obstructions where the outside coloring may be changed.

## 3. Complete small replay (no solver, no floating arithmetic)
```js
function pop(x){let c=0;while(x){x&=x-1;c++}return c}
for(let p of [4,5]){
 let N=1<<p,all=N-1,W=Array.from({length:N},(_,x)=>x).filter(x=>pop(x)>=2&&pop(x)<=p-2),n=W.length,M=1<<n;
 let a=W.map(x=>W.reduce((m,y,i)=>m|(((x&y)&&((x|y)!==all)?1:0)<<i),0));
 let best=0;
 for(let s=1;s<M;s++){
  let y=M-1,or=0,and=all;
  for(let t=s;t;){let l=t&-t,i=31-Math.clz32(l);t^=l;or|=W[i];and&=W[i];y&=a[i]}
  if(or!==all||and!==0)continue;
  or=0;and=all;
  for(let t=y;t;){let l=t&-t,i=31-Math.clz32(l);t^=l;or|=W[i];and&=W[i]}
  if(or!==all||and!==0)continue;
  best=Math.max(best,pop(s)*pop(y))
 }
 if(best!==([0,0,0,0,9,36][p]))throw Error('mismatch');
 console.log(p,best)
}
```
Executed outcomes 4 ->9, 5 ->36. As a separate check enumerating only majority-closed flexible banks on admissible masks gave 18 banks at p4, 3220 at p5, with the same maxima. This optional restriction is unnecessary for the upper bounds.

## 4. Three archive translations
- [June Paley star-star reduced core/subdivision enumeration](https://github.com/eliottcassidy2000/math/commit/05746e49c16c5315f9cca66e6b791fa199d919a7): a long series path can retain exactly the original boundary relation; alternating paths here preserve one forbidden binary assignment.
- [March tournament depth-width forbidden values](https://github.com/eliottcassidy2000/math/commit/e1add4cd7a9fda6f854e340c7e58fb2af3ef357e): motivates replacing an aggregate entropy budget by a sharp finite set of realizable widths under named constraints.
- [March tournament majority/triangle-stress dynamics](https://github.com/eliottcassidy2000/math/commit/86de3aa2e206766a304b7ee1c5ea826d256f14e9): here majority is an exact closure operation, not a heuristic iteration; the two opposite ternary gates attain the bound.

The first genuine full-flexibility semiseam obstruction occurs at four ports, but the general entropy bound first becomes sharp in that regime at six. This delineates the scope of the local atlas. For degree-nine one must still exploit the limited number of internal sites and coordinate-level structure, rather than relying on arbitrary-bank entropy alone. General #151 remains open.
