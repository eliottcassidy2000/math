# Once-only pooled cut parity: exact many-band budgets

**Theorem (pooled parity, not raw edges).** There are G disjoint connected graph boards, with cut-space dimensions d_i=|V_i|−1. The input is all-zero or one nonzero cut on exactly one board. A report is any nonzero binary linear functional on a single board's cut space, and each functional is read at most once per board. At most one returned report is wrong. Write H=Σ_i(d_i+1). For d_i≥3 the exact adaptive budget for zero versus nonzero is **H+2**. The exact fixed budget is **Σ_i(d_i+r_i)**, with r_i the least r such that 2^r≥d_i+r+1. A board of dimension 1 or 2 makes the task impossible. A report spanning several physical edges is assumed to exist as a single independently faultable output; its raw-edge cost is not counted here.

This extends [the physical cut detection atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/physical-cut-detection-one-lie-petersen.md) and complements [the fixed-star/two-mark palette](moore-cycle-to-petersen-one-fault-cut-checks.md). In the former the hidden input is a cut, but the reads are raw; in the latter the hidden input is two marked edges and the available pooled reads pair them with cuts. Here the *input* is a cut and the measurement can pool any edge set. Fix a root vertex and write the cut as an XOR of the two endpoint labels. A spanning tree's edge bits are independent coordinates; arbitrary parity of those coordinates gives the required functionals. Equivalently, summing along a path telescopes its interior endpoints, while summing around a cycle reads zero.

| Graph board | d | Fixed, G copies | Adaptive, G copies |
|---|---:|---:|---:|
| Triangle link | 2 | Impossible | Impossible |
| Pentagon link (degree-two diameter-two Moore graph) | 4 | 7G | 5G+2 |
| Tetrahedron (parent plus three child ports) | 3 | 6G | 4G+2 |
| Petersen (antipodal dodecahedral quotient) | 9 | 13G | 10G+2 |
| Dodecahedral graph before quotient | 19 | 24G | 20G+2 |

## Adaptive upper bound
On each board, first read d basis coordinates and their total parity. Return zero on no positives; two or more positives rule out zero. Exactly one positive singles out a board and coordinate j. In all other boards any honest nonzero word would have even weight at least two, so no rival lives there. On the suspect board, the lie is spent under both hypotheses (the true initial response has even weight). Every surviving nonzero possibility takes value 1 on functional a_j. For d≥4, choose b with neither b nor b+a_j in the used set or zero. The union of the two forbidden sets has at most 2(d+2)<2^d elements. Read both fresh parities, and take their XOR. At d=3 choose any two independent even-weight functionals. Their common kernel is {000,111}; the possible nonzero inputs after one positive have basis weight one or two, so at least one new report is positive. This is exact with no repeat.

## Adaptive lower bound
On the all-zero path every board must give a linear response code of minimum distance at least two: otherwise a cut with at most one reported 1 could have produced that path. Thus each board needs at least d_i+1 reads. A length d+1 code of rank d with minimum distance two is precisely the even-weight code: its unique parity equation must include every coordinate to exclude every unit word. If the last query completing such a board instead returns 1, this alternate prefix leaves the full set of weight-two rivals containing that coordinate j, and also the all-zero input. One further query could distinguish them all from zero only by taking value 1 on each such rival. The d words e_j+e_k (k≠j) are a basis of this code, so the only such query is a_j itself, forbidden.

If the all-zero path has exactly H reads, its last query therefore needs at least two further reads on a positive. If it has H+1, exactly one board is upgraded to d+2 reads. Under an H+1 budget, the last query must be in that upgraded board: finishing a standard board at the last step would already lose. The penultimate query must also be in the upgraded board, since finishing a standard board there would leave only one read. Drop the last query: the upgraded board's remaining prefix has rank d, since the final distance-two code stays injective after puncturing. It has no weight-one codeword: any such word would have to become weight two with a 1 on the last coordinate, making a positive on that last read ambiguous with zero. Hence the prefix is again the full even-weight code of length d+1. A positive at the penultimate read now needs two fresh reads; only one remains. This covers arbitrary adaptive reordering and unequal board sizes.

## Fixed bank
Every board's code must have minimum distance three. A full-rank parity check with r=n−d rows must have n nonzero, distinct columns. Conversely construct a systematic check [A|I_r]. Use d distinct nonunit columns for A, starting with the r incidence vectors of consecutive pairs on an r-cycle. For d≥3 the minimal r is at least 3 and d≥r; enough columns exist by the counting inequality. The coordinate functionals of the resulting generator are all distinct and nonzero: its systematic part is a basis, while the r other columns have weight at least two and are distinguishable already on the cycle-pair seed. Hence it respects the once-only rule. At d≤2 even the full nonzero dual bank has distance at most two; feeding an ambiguous transcript to any decision tree shows impossibility.

The literal arithmetic target remains separate: one pooled bit must be shown to come from an actual table observation if the *physical* 3G versus 2G model is to change. The exact tradeoff here says what happens if the observation realizes an entire dual cut space, rather than just a few favored parity checks.

## Adjacent and archive draws
The proof uses the same distinction between compressed loss and named information as the [Ferrers decimal sidecar](https://github.com/eliottcassidy2000/math/blob/ec687abacdcae3763b3a159ff65f4ce74398ce10/research/ferrers-decimal-width-fixed-sidecar.md): adaptive repairs need not be a single universal report. The [Farey–Kuratowski guardrail](https://github.com/eliottcassidy2000/math/blob/ec687abacdcae3763b3a159ff65f4ce74398ce10/04-computation/lrc14_farey_perfect_kuratowski_codex_s144.py) similarly separates a shared number from the actual graph obstruction. The [Paley rotation Farey sweep](https://github.com/eliottcassidy2000/math/blob/ec687abacdcae3763b3a159ff65f4ce74398ce10/04-computation/experiments/paley_rotation_farey_sweep_20261017.py) cancels interior order into a step-indexed invariant; here only parity survives, and the last two named reports matter. These are structural comparisons, not reductions from those problems.

## JS replay (constructive side)
Run with Node to check distance and the feedback policy on all inputs and single-lie positions for dimensions 3–12 and up to three bands. The lower bounds are proved above.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n}
const parity=x=>pc(x)&1
function banks(d){
 const U=(1<<d)-1,B=Array.from({length:d},(_,i)=>1<<i),core=[...B,U]
 const repair=core.map(a=>d===3?[3,5]:(()=>{
   for(let b=1;b<=U;b++) if(!core.includes(b)&&b!==a&&!core.includes(b^a))return [b,b^a]
   throw Error('no repair')
 })())
 let r=1;while((1<<r)<d+r+1)r++
 let H=Array.from({length:r},(_,i)=>(1<<i)|(1<<((i+1)%r)))
 for(let j=1;H.length<d;j++)if(pc(j)>=2&&!H.includes(j))H.push(j)
 const fixed=[...B,...Array.from({length:r},(_,j)=>H.reduce((t,h,i)=>t|(((h>>j)&1)<<i),0))]
 if(new Set(fixed).size!==fixed.length)throw Error('repeat')
 return {core,repair,fixed}
}
let tested=0
for(let d=3;d<=12;d++){
 const {core,repair,fixed}=banks(d);
 for(let x=1;x<(1<<d);x++)if(fixed.reduce((s,b)=>s+parity(x&b),0)<3)throw Error('distance');
 for(let G of [1,2,3]){
   for(let mark=-1;mark<G;mark++) for(let x=mark<0?0:1;x<(mark<0?1:1<<d);x++){
     for(let fault=-1;fault<(d+1)*G+2;fault++){
       let k=0,ones=[],used=new Set();
       const read=(g,b)=>{const key=g+':'+b;if(used.has(key))throw Error('repeat');used.add(key);
         return (g===mark?parity(x&b):0)^(k++===fault?1:0)
       };
       for(let g=0;g<G;g++)for(let j=0;j<core.length;j++)if(read(g,core[j]))ones.push([g,j]);
       let yes=ones.length>=2;
       if(ones.length===1){const [g,j]=ones[0]; for(const b of repair[j]) if(read(g,b))yes=true;}
       if(yes!==(mark>=0)||k>(d+1)*G+2)throw Error('policy');
       tested++;
     }
   }
 }
}
console.log(tested);
```
