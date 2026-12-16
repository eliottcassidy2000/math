# A phase census at the corners of the 27-letter Gilbreath repair frontier

Start with the [defect/cap frontier](https://github.com/eliottcassidy2000/math/blob/5083ac6a4dd2efc6360b44fbe25ac636ec214d32/research/heraclitus_gilbreath_wheel11_repair_complete_defect_frontier.md) for the word 121121211221122112121122121. A defect is an absolute difference of positive half-gaps greater than its prescribed least positive residue c=1 or 2. All counts here use this one displayed orientation, and count positive gap sequences, not actual prime occurrences. This applies the distinction between gap counts and start-weighted counts from the [alternating-band joint phases](https://github.com/eliottcassidy2000/math/blob/0485115e7cb5f488e4af894c63f62aacbd47d2b6/research/gilbreath-alternating-wheel-joint-phase-moments.md) to nonperiodic repaired patterns.

| residue c | cap | defect budget | sequences through 11 | sequences passing every prime | all allowed (sequence, start) phases through 23 |
|--:|--:|--:|--:|--:|--:|
| 1 | 8 | 5 | 1 | 1 | 30 |
| 1 | 11 | 3 | 4 | 4 | 320 |
| 2 | 11 | 5 | 4 | 1 | 36 |
| 2 | 12 | 4 | 2 | 0 | 0 |
| 2 | 13 | 4 | 7 | 3 | 121 |
| 2 | 16 | 3 | 2 | 0 | 0 |
| 2 | 17 | 3 | 25 | 18 | 1703 |

In both zero-survivor rows the only prime that kills either remaining sequence is **13**. Thus the larger wheels do not need to combine to create those two corners: 13 already raises the four-defect cap from 12 to 13 and the three-defect cap from 16 to 17. For these wheel-only lower caps the values 12 and 16 can also be checked against the corresponding smaller caps; the table itself only states the boundary rejection and the minimizing all-prime caps.

At residue 1, cap 11, budget 3, the four tapes have respectively 140,84,56,40 allowed start classes modulo the product of all primes through 23. Two uniform joint phases agree on their gap tape with probability 31392/320² instead of 1/4 in a uniform sample of tapes. At residue 2, cap 13, budget 4, the weights are 25,48,48. This means the same repair frontier has nonuniform phase weights even when every witness has the same defect count and cap.

**Method.** Compute the minimum remaining defect cost for each (position, point residue modulo 1155, previous gap) by backward dynamic programming. Enumerate only branches that can reach the budget, carrying the occupied offset masks at primes 13,17,19,23. Deduplicate by the actual gap tape, not its starting phase on the small wheel. To recover the count of starts through 23, for each surviving tape multiply p minus the number of its occupied cumulative doubled-gap residues modulo p. All primes above 27 necessarily have an omitted class. For 3 there is exactly one allowed initial class and it is the prescribed one, since the word visits both nonzero residues. This is an exact CRT count, not a prime-frequency estimate.

```javascript
function solve(B,c,budget,W=1155){
 const w=Array.from("121121211221122112121122121",Number);
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 const units=Array.from({length:W},(_,i)=>gcd(i,W)===1);
 let L=Array.from({length:w.length},()=>new Int32Array(W*(B+1)).fill(99));
 for(let x=1;x<W;x++)if(units[x]&&x%3===w.at(-1))for(let h=1;h<=B;h++)L.at(-1)[x*(B+1)+h]=0;
 for(let i=w.length-2;i>=0;i--)for(let x=1;x<W;x++)if(units[x]&&x%3===w[i])for(let h=0;h<=B;h++)for(let g=1;g<=B;g++){let d=h?Math.abs(h-g):c;if(d%3!==c)continue;let y=(x+2*g)%W;let z=(d!==c)+L[i+1][y*(B+1)+g];const j=x*(B+1)+h;if(z<L[i][j])L[i][j]=z}
 let m=99,initial=[];
 for(let x=1;x<W;x++)if(L[0][x*(B+1)]<99){m=Math.min(m,L[0][x*(B+1)]);initial.push(x)}
 const ps=[13,17,19,23],full=ps.map(p=>(1<<p)-1);

 const out=new Map;
 function rec(i,x,h,t,os,ms,gaps) {
  if(i===26){const key=gaps.join(",");if(!out.has(key))out.set(key,{mask:ms.reduce((acc,v,j)=>acc|((v===full[j])<<j),0),n:0});out.get(key).n++;return}
  for(let g=1;g<=B;g++){let d=h?Math.abs(h-g):c;if(d%3!==c)continue;let y=(x+2*g)%W;let t1=t-(d!==c);if(L[i+1][y*(B+1)+g]>t1)continue;let o=os+2*g,ms1=ms.map((v,j)=>v|1<<(o%ps[j]));rec(i+1,y,g,t1,o,ms1,[...gaps,g]);}
 }
 for(let x of initial)if(L[0][x*(B+1)]<=budget)rec(0,x,0,budget,0,[1,1,1,1],[]);
 const ct={};for(const {mask,n} of out.values()){ct[mask]??=[0,0];ct[mask][0]++;ct[mask][1]+=n}
 let weights=[...out].filter(j=>j[1].mask===0).map(([g])=>{let o=[0];for(let n of g.split(',').map(Number))o.push(o.at(-1)+2*n);return [2,3,5,7,11,13,17,19,23].map(p=>p-new Set(o.map(z=>z%p)).size).reduce((a,b)=>a*b,1)});return {m,ct,weights,total:weights.reduce((a,b)=>a+b,0)}
}
for(const [c,B,b] of [[1,8,5],[1,11,3],[2,11,5],[2,12,4],
                       [2,13,4],[2,16,3],[2,17,3]]) {
  console.log(c,B,b,solve(B,c,b));
}
```
