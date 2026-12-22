# Named raw-anchor and exact-span fault budgets on the 52-span actual-prime matching cube

**FINITE-EXACT.** [Riemann's independent odd-prime cube anchor transport](https://github.com/eliottcassidy2000/math/blob/248b72e418c3ff9b37f08006e3d579242c5a9423/research/riemann-gilbreath-odd-prime-phase-cube-all-anchor-transport.md) makes every actual prime a full CRT decoder on the independent 216-span cube. That strong transport fails on the shared matching [52-span actual cube](https://github.com/eliottcassidy2000/math/blob/9980d4472fa52de01afb257ea4caeeb20b9e2a3a/research/lagrange-gilbreath-52-span-actual-matching-reversal-prime-banks.md), whose 16 states already have unconditional consecutive-prime witnesses.

Write the offsets of template A as 0,{6,18},{22,24},30,40,{46,52}; mask m chooses the larger offset in each binary slot in order. The two possible start phases modulo 35 for each mask are [11,32],[1,11],[13,27],[8,13],[17,31],[1,29],[17,27],[29,34] and half-gap apices 0,4,0,2,1,3,1,3. Read at most once from each distinct physical query:
* P_i = actual prime at slot i mod35 (i=0..5).
* D_ij = exact integer gap from slot i to j (i<j).

These are 21 separate named reports; the target is only the apex. A lie may be any false value, and an erasure is flagged; budgets are global across reports. If the reports share a corrupted measurement origin, this independent-report fault model need not apply.

## Fixed-bank results

Opposite-apex words must have distance at least h=2t+e+1 for t lies and e erasures. Necessity: erase e disagreements, split the remaining at most 2t between lies under the two states. Sufficiency: inconsistent target states cannot both survive. Exhaustion over distinct query subsets yields:

| Required distance h | All P and D: min cost | number of optima | D alone: min cost |
|---:|---:|---:|---:|
|1|2|24|2|
|2|3|4|3|
|3|5|13|6|
|4|7|9|9|
|5|10|63|12|
|6|13|21|infeasible|

Distance seven is impossible even with all 21 queries. Example clean optimum P1,P5 (the only raw-only minimum); without fault these two jointly decode the apex. But raw-only full bank has distance one: at common phase11, mask0 and mask1 differ solely in slot1, their apices 0 and4. Likewise phase1 with masks1/5 changes only slot5, apex4 versus3. Therefore even one flagged erasure is fatal to raw-only observations. Adding merely adjacent spans or merely start-anchored spans gives maximum distance two, still impossible with a single silent lie. The nonlocal span D15 is particularly useful, as it distinguishes both endpoint-toggle ambiguities. For one lie plus one flagged erasure, all query types cost seven fixed (e.g. P1,P5,D01,D05,D12,D15,D25), unlike the independent cube cost four raw reads.

## Adaptive results

All 21 freely chosen distinct reports give exactly four adaptive reads for one lie, and six for one lie plus one erasure, saving one against the fixed optimum in each case. No adaptive strategy of depth 3 or 5 respectively succeeds.

The dynamic state (A,B,U,e) retains candidates consistent with zero or one lie, used physical queries U, and remaining erasures e. For agreement mask G, the successor is (A intersect G,(B intersect G) union (A minus G)). A flagged erasure retains A,B and reduces e. A response absent from all live states gives (empty,A). A state terminates iff every live candidate has equal apex. The finite recurrence tests every distinct query and all response branches. For pruning, any two opposite-apex candidates i,j with remaining lie budgets t_i,t_j need at least 1+e+t_i+t_j distinguishing unused queries, and at least that many remaining reads. An adversary can erase up to e distinguishing queries and split the rest among the two lie budgets. Thus the prune does not remove a winning strategy.

## Replay (exact finite masks)

```js
const phase=[[11,32],[1,11],[13,27],[8,13],[17,31],[1,29],[17,27],[29,34]];
const apex=[0,4,0,2,1,3,1,3],state=[];
for(let m=0;m<8;m++)for(let r of phase[m])state.push({m:r,a:[0,[6,18][m&1],[22,24][m>>1&1],30,40,[46,52][m>>2&1]],phase:r,apex:apex[m]});
let Q=[];for(let i=0;i<6;i++)Q.push({name:"P"+i,v:state.map(s=>(s.phase+s.a[i])%35)});
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)Q.push({name:"D"+i+j,v:state.map(s=>s.a[j]-s.a[i])});
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c},pairs=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(state[i].apex!==state[j].apex){
 let D=0;for(let q=0;q<Q.length;q++)if(Q[q].v[i]!==Q[q].v[j])D|=1<<q;pairs.push([1<<i,1<<j,D]);
}
const rows=[];
for(let h=1;h<=6;h++){let count=0,k=0;function walk(i,l,b){if(!l){if(pairs.every(x=>pc(x[2]&b)>=h))count++;return;}for(let q=i;q<=Q.length-l;q++)walk(q+1,l-1,b|1<<q);}
 for(k=h;k<=Q.length;k++){count=0;walk(0,k,0);if(count)break;}rows.push([k,count]);
}
if(JSON.stringify(rows)!=="[[2,24],[3,4],[5,13],[7,9],[10,63],[13,21]]")throw Error(rows);
const masks=Q.map(q=>{let M=new Map;for(let i=0;i<16;i++)M.set(q.v[i],(M.get(q.v[i])??0)|(1<<i));return [...M.values()]});
let ap=new Map;for(let i=0;i<16;i++)ap.set(state[i].apex,(ap.get(state[i].apex)??0)|(1<<i));
const ac=[...ap.values()],all=(1<<16)-1;
function solve(e0,h0){
 let memo=new Set;
 function win(A,B,U,e,h){let s=A|B;if(!s||ac.some(x=>(s&~x)===0))return true;if(h<=0)return false;
  for(let [i,j,D] of pairs)if((s&i)&&(s&j)){let need=((A&i)?1:0)+((A&j)?1:0)+e+1;if(h<need||pc(D&~U)<need)return false;}
  let key=[A,B,U,e,h].join();if(memo.has(key))return false;
  for(let q=0;q<Q.length;q++)if(!(U>>q&1)){
   let branch=[];for(let m of masks[q]){let a=A&m,b=(B&m)|(A&~m);if(a|b)branch.push([a,b,e]);}
   if(A)branch.push([0,A,e]);if(e)branch.push([A,B,e-1]);
   if(branch.every(([a,b,f])=>win(a,b,U|1<<q,f,h-1)))return true;
  }memo.add(key);return false;
 }
 return win(all,0,0,e0,h0);
}
if(solve(0,3)||!solve(0,4)||solve(1,5)||!solve(1,6))throw Error("adaptive");
```

## Three archive transfers

* [Rule30 quotient-gate adversarial experiments](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/fermat_rule30_quotient_gate_adversarial_query_budgets_20261211.md) explicitly decodes a function rather than the whole hidden tile. We similarly use opposite-apex pairs; equal-apex phase ambiguity does not impose unnecessary reads.
* [Final-pair grouped boundary](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/final-pair-small-distance-grouped-boundary.md) separates the last physically available comparison from arbitrary full-state reads. Here nonadjacent spans provide the essential extra physical report types.
* [Calibrated circular-reference noise](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/tournament-clock-calibrated-anchors-sharp-physical-noise-constant.md) motivates checking physical lifts instead of treating all projected anchors as equivalent. The raw anchor code collapses exactly on two same-phase single-slot flips.

This is exact finite apex readout on the actual 16 states of an interior prime template, not a universal bound on prime gap heights or leading ones.
