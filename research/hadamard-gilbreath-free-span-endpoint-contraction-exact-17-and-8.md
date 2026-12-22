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

For arbitrary positive tapes the contracted graph distance can be proved for every cut using Fermat's open-chamber perturbation (only perturb heights vanishing on endpoints). On actual primes the lower bound is established here for L=5,11. This is not a prime-2 leading-wall proof. The next issue is how to supply a reliable total span and the selected interval heights from coarser arithmetic data; the exact quotient tells us that purchasing a fault-protected span costs more than the single read saved unless it was genuinely available.
