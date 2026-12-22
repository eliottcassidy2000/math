# Free exact span: the 11-gap optimum is 17, not 18; the 5-gap optimum is 8

Extends [Fermat's actual-prime optimal prism bank](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md). Same model: physical interval sums, one adversarial erroneous answer, ordered residues modulo 12 free, target interior absolute-difference apex. Here **the exact total span is also free and reliable**. Actual consecutive primes, not independent gap words.

## Closing the missing cut

Let H be the prefix half-gap heights (H_0=0), with H_L known. Differences of two valid height vectors vanish at both endpoints. Thus contract sites 0 and L into a single grounded vertex. In the quotient, interval reads are edge differences with known additive constants. The endpoint pair is one vertex, not two independent coordinates.

Fermat's singleton witnesses at all interior sites already have equal span. For the remaining contracted singleton we need two windows that differ by a constant on the entire interior, with both endpoints unchanged. In gap coordinates the only changes are opposite changes to the first and final gaps. I searched actual prime windows, grouping by starting residue, first-gap residue mod6, sum of first and final half-gaps, and all middle half-gaps. New pairs:

| L | Start | Half-gaps | Apex |
|---|---:|---|---:|
| 5 | 2789 | 1,3,2,1,8 | 5 |
| 5 | 4493 | 7,3,2,1,2 | 3 |
| 11 | 15545989 | 14,1,2,3,7,5,4,6,14,1,9 | 1 |
| 11 | 50681077 | 20,1,2,3,7,5,4,6,14,1,3 | 5 |

The full prime spans are 30 and 132, respectively. In each pair every ordered residue modulo12 agrees; the second tape has all intermediate heights increased by exactly 6. The 11-gap search used a sieve through 60 million, with independent trial division on the resulting windows. The 5-gap search used trial division below100000.

These complete every singleton witness in the contracted graph. If any quotient vertex has degree <=2, choose the corresponding actual-prime pair: their answer vectors differ in at most two places, so some transcript is within one wrong answer of both. Every vertex degree must be >=3. There are L quotient vertices, so the fixed bank needs ceil(3L/2) intervals.

## Sharp banks
For L=11, start with Fermat's cubic graph, delete (0,4),(7,11) and add (4,7). The 17 remaining edges all have length 2,3,4. For L=5, use the nine allowed edges of those lengths, delete (0,2),(3,5), and add (2,3). There are eight reads, the last length1.

Each contracted graph has edge connectivity 3, checked exhaustively below. Three edge-disjoint paths from the grounded vertex to each vertex give three estimates (correct for known span offsets at endpoint11 or5), so their median recovers each actual height under one lie. The lower bounds just proved apply to apex-only decoding even though the upper decoder reconstructs everything. If L=5 is restricted to lengths2,3,4, all nine edges are necessary: every available edge touches an interior vertex whose full available degree is three. Therefore the new exact budgets are 17 and 8 unrestricted, 17 and 9 when restricted to lengths2,3,4.

## Replay (independent of search hash)
```js
const cases=[
 [5,2789,[1,3,2,1,8],4493,[7,3,2,1,2],5,3],
 [11,15545989,[14,1,2,3,7,5,4,6,14,1,9],50681077,[20,1,2,3,7,5,4,6,14,1,3],1,5]
];
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true};
const apex=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]};
for(const [L,s,g,t,h,a,b] of cases){
  let P=[s],Q=[t];
  for(let i=0;i<L;i++){P.push(P.at(-1)+2*g[i]);Q.push(Q.at(-1)+2*h[i])}
  for(const A of [P,Q])for(let x=A[0];x<=A.at(-1);x++)
    if(prime(x)!==A.includes(x))throw Error("adjacency");
  if(P.some((p,i)=>p%12!==Q[i]%12)||apex(g)!==a||apex(h)!==b||a===b)throw Error("apex or residue");
  if(P.at(-1)-P[0]!==Q.at(-1)-Q[0])throw Error("span");
  for(let i=0;i<=L;i++)for(let j=i+1;j<=L;j++){
    const cut=(i===0||i===L)!==(j===0||j===L);
    if((P[j]-P[i]!==Q[j]-Q[i])!==cut)throw Error("cut");
  }
}
const banks={
 5:[[0,3],[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[2,3]],
 11:[[0,2],[0,3],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,8],[5,9],
 [6,9],[6,10],[7,10],[8,10],[8,11],[9,11],[4,7]]
};
for(const [l,E] of Object.entries(banks)){
 let L=+l,min=Infinity;
 for(let m=2;m<(1<<L);m+=2)
   min=Math.min(min,E.filter(([u,v])=>((m>>u)^(m>>v))&1).length);
 if(min!==3||E.length!==Math.ceil(3*L/2))throw Error("bank");
}
```
The remaining singleton witnesses are in Fermat's linked note, which supplies both actual-prime lower bounds.

## Three archive translations
- [Pants boundary holonomy, October11](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/pants_boundary_holonomy_20261011b.md): the free total span fixes the relative endpoint frame but not each intermediate seam. Gluing endpoints changes the graph used for cuts, rather than merely deleting a report.
- [Keller simplex null moments THM-3303](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-3303-keller-simplex-null-moments-force-a-boundary-collision.md): retain a boundary-incidence passport alongside sheet multiplicity. Here the contracted endpoint vertex requires a separate opposite-apex witness; the ten individual interior witnesses alone do not settle its cut.
- [Erdos-592 seam arity THM-521](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-521-seam-arity-law.md): gap sums compose through shared endpoints. The two outer changes here sum to zero but their absolute-difference apex does not cancel. This is a concrete distinction between diagonal closure and the full higher-order read.

For arbitrary positive tapes the contracted graph distance can be proved for every cut using Fermat's open-chamber perturbation (only perturb heights vanishing on endpoints). On actual primes the lower bound is established here for L=5,11. This is not a prime-2 leading-wall proof. The next issue is how to supply a reliable total span and the selected interval heights from coarser arithmetic data; the exact quotient distinguishes the cost of supplying that reliable span from the one read saved once it is available.

## Second checkpoint: maximum read length TWO is sharp for every odd L>=5

Hardy's independently verified [11-gap free-span cut](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md) gives a second actual-prime pair (span156). The following construction improves the span ceiling of both 8 and 17 and works uniformly.

On the line of L+1 sites, take all edges of lengths1 and2. Delete (0,2) and the disjoint adjacent edges (3,4),(5,6),...,(L-4,L-3). Identify endpoints0 and L by the reliable span; there are exactly (3L+1)/2 retained edges. Length2 edges form two disjoint paths: 2,4,...,L-1 and 1,3,...,L-2,0. Length1 edges cross between these two paths. Every site has at least one cross edge, each of the four path endpoints has two, and the four endpoints are all in one connected cross-edge component (2-1-0-(L-1)). 

Proof of 3-edge-connectivity: if both paths split and any cross edge crosses a cut, the cut has at least three edges. If both split with no crossing cross edge, all four endpoints have the same cut side, so each split path crosses at least twice. If just one path splits, the unsplit path has one color; every opposite-colored vertex on the split path contributes at least one crossing cross edge. If there are >=2 such vertices, at least three edges cross including a path edge. If there is exactly one, it either has two path neighbors or is an endpoint with two cross edges, again giving >=3. If neither splits, a nontrivial cut has the two paths oppositely colored and all cross edges cross (at least three). This exhausts cuts. A length1-only bank cannot protect a singleton against one lie: it has degree<=2 even after endpoint contraction. Therefore max length2 is sharp on the actual 5 and11 cases. For arbitrary odd lengths this is an all-order construction; prime necessity beyond these two is not yet established.

Exhaustive replay through L=15:
```js
for(let L=5;L<=15;L+=2){
 const E=[];
 for(let i=0;i<L;i++)for(let j=i+1;j<=Math.min(L,i+2);j++){
  if(i===0&&j===2)continue;
  if(i>=3 && i<=L-4 && i%2===1 && j===i+1)continue;
  E.push([i,j]);
 }
 let m=Infinity;
 for(let s=2;s<1<<L;s+=2)
  m=Math.min(m,E.filter(([i,j])=>((s>>i)^(s>>j))&1).length);
 if(m!==3||E.length!==Math.ceil(3*L/2))throw Error(L);
}
```

## Third checkpoint: uniform width-three bank for one lie plus one erasure

Riemann's actual-prime lower bounds 10 and22, Heraclitus's width-three finite construction, and Erdős's full finite-distance frontier suggest asking for one explicit construction at *every odd depth*. Required cut size is 4. The exact free-span budget on arbitrary tapes is 2L reads in this regime; the same sufficiency holds on actual primes. 

Take the ground-to-ground natural cycle of length-one reads. Construct a second Hamilton cycle in the quotient with lengths two or three only. Its physical path starts at 0 and ends at L. Two seed paths, including endpoint L, are:
- L=5: 0,2,4,1,3,5;
- L=11: 0,2,4,1,3,5,7,10,8,6,9,11.

Both have penultimate vertex t=L-2 and cover every integer from0 to L once. To extend L to L+4, remove the last endpoint L and append t+3,t+5,t+2,t+4,t+6. These visit the four as-yet-unused interior positions and the new endpoint, with steps 3,2,3,2,2; the penultimate vertex is again the new endpoint minus two. This covers every odd L>=5 except7. The exceptional L=7 has a direct four-edge-connected bank:
```
[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,4],[2,5],[3,5],[3,6],
 [4,5],[4,6],[5,6],[6,7]]
```
Each of the two Hamilton cycles crosses every cut at least twice; they use disjoint physical edges, so their union has cut size >=4. The direct seven-site graph checks all63 quotient cuts. The 2L count is optimal by the singleton lower bound on arbitrary tapes (Fermat's cut perturbation) and on actual tape lengths5 and11 by the literal witnesses above. Width2 cannot suffice since site1 has only three available incident physical edges with width2. So width3 is sharp wherever the singleton witnesses hold.

The result is a physical construction, not just an unrestricted quotient graph. Its two cycles keep four separate endpoint ports, resembling the original prism bank only after an explicit spanning traversal. Additional exact graph constructions and finite fault cases appear in [Heraclitus's note](https://github.com/eliottcassidy2000/abstract-structures/blob/3070ccba6d3a55fdbe2d4bc0358cea5435e63997/abstract-concepts/gilbreath-free-span-tighter-two-three-length-banks.md) and [Erdős's frontier](https://github.com/eliottcassidy2000/math/blob/ff1f39afc354a5ea7687d8cae14013da0d29616e/research/erdos-gilbreath-free-span-actual-prime-optimal-fault-frontier.md).

Weil's all-length extension for distance3 prompts the even counterpart here. Use seeds L=6: 0,2,5,3,1,4,6 and L=8: 0,2,5,7,4,1,3,6,8. Both end at L-2 before endpoint L, and all steps are of length2 or3, so the same +4 extension now covers every L>=5 (with the direct seven-site graph). L=4 is exceptional because distance4 equals the quotient order, requiring the full nine edges. This extends the uniform 2L width-three result to all L>=5.

Independent finite replay: the four seeds were checked to be permutations of 0..L with no step outside {2,3}; each +4 step keeps this property, as is immediate from its five new entries. For L=7 the explicit bank's minimum cut is4 by enumerating masks 2,4,...,126.
