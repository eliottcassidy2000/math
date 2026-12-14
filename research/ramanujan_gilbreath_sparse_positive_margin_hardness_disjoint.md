# Three readouts per inequality already make disjoint wheel repair NP-complete

The [threshold-network inverse](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md) exactly handles one lower margin even for crossing locks. [Two lower margins for disjoint spans](https://github.com/eliottcassidy2000/math/blob/782f570c47468d9bc99095b14870e6007a7510ba/research/heraclitus_gilbreath_two_mark_staircase_wheel_inverse_20261214.md) admit an exact staircase computation. Separate from the [two dense margins with crossing span hardness](https://github.com/eliottcassidy2000/math/blob/2a40f0e36bf957ee6f72239e9d76f138a162f806/research/gilbreath_fixed_chart_rounding_ideals_two_margin_hardness_20261214.md), the number of margins alone is a complexity barrier: allowing an input-sized bank of lower margins is strongly NP-complete with **disjoint two-driver spans, radius 1, W=3, and at most three +1 coefficients in each row**. Thus one need not use negative coefficients, shared rounding or crossing locks for the barrier.

Use one span with original half-gaps (2,4) for each Boolean variable, and lock each total to 6. The resulting baseline full-span length is 12, so every endpoint has phase 0 mod 3 when measured relative to the first label. Forbid the shared relative class 2. At radius 1 the first edit x is −1, 0 or 1, the second edit is −x, and all edited half-gaps are positive. The middle's residue is 4+2x mod 3: class 2 precisely for x=−1. The allowed edit pairs are therefore exactly (0,0) and (1,−1), independently in each span. This is a literal two-read port: read the first driver for x, the second for −x.

Reduce 3-SAT with three distinct variables in each clause: in a clause read the first driver for each positive literal and the second for each negative literal. If b literals are negative, demand that the sum of those three selected edits is at least 1−b. The score plus b counts true literals exactly, so a shared solution exists exactly for a satisfying assignment. Each row is 0/1; no row reads more than three drivers. The map from witnesses to satisfying assignments is one-to-one. Membership in NP is immediate, and every input integer other than index/size fields is bounded by a constant. If the omitted class is not prescribed, append one frozen half-gap of size 2, so an endpoint in class 1 joins the already occupied 0 and forces the same omitted class 2. The optional pad is locked and carries no read coefficients.

On the all-eight-clause unsatisfiable instance the LP relaxation even accepts x=1/2 simultaneously at every variable: every clause's relaxed true-literal count is 3/2. This is a simple obstruction to separate maxima or common-edge envelopes replacing a genuinely joint feasibility calculation. The [shared rounding atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/8ca9b621b006b7368d2f73657ae838953fc07723/cards/marked-ray-escape/gilbreath-shared-rounding-multi-margin-loss.md) gives a useful contrasting sufficient-slack theorem. The reduction is for arbitrary banks of marked reads, not reads forced by one absolute-difference fold on actual primes. The underlying span graph is a line, but the clause-to-span incidence is not locally constrained.

Exact replay checks all 256 selections of the eight clauses on three variables.

```js

const md=(a,m)=>(a%m+m)%m;
function solve(n,clauses){
 let x=[],ed=[],checks=0, good=0;
 function go(i){
  if(i===n){
   checks++;if(!clauses.every(C=>C.reduce((u,[j,b])=>u+ed[2*j+(b?0:1)],0)>=1-C.filter(([,b])=>!b).length))return;
   good++;return;
  }
  for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++){
   if(a+b||Math.min(2+a,4+b)<1||md(12*i+4+2*a,3)===2)continue;
   ed.push(a,b);go(i+1);ed.pop();ed.pop();
  }
 }go(0);return [checks,good];
}
const clauses=Array.from({length:8},(_,u)=>Array.from({length:3},(_,j)=>[j,!!(u>>j&1)]));
for(let m=0;m<256;m++){
 let C=clauses.filter((_,j)=>m>>j&1),[total,got]=solve(3,C);
 let want=0;for(let f=0;f<8;f++)if(C.every(D=>D.some(([j,b])=>!!(f>>j&1)===b)))want++;
 if(total!==8||got!==want)throw Error(JSON.stringify({m,total,got,want}));
}
console.log("256 exact clause banks");

```
