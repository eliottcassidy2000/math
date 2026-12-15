# Adaptive noisy Fermat-spine repair: exact cost of a scarce parity read

The [fixed-bank distance law](https://github.com/eliottcassidy2000/math/commit/6ed8d73f2b8050c419f275e119383012fced0cd4) gives an exact procurement test. In the coarsest actual readout model, feedback instead gives the following sharp worst-case budget. Take tail rung index s; write a=s mod 2 and b=s mod 3. A direct read E reports just parity a (for example, the eventual residue mod 7); G reads the phase b of a period-three clock (for example mod 29); V reads W mod 9, relabeling its three values by the even candidate's b. The opposite-branch equal-volume pairs (2,3),(4,5),(0,1) mod 6 give V=b−a mod 3. All six states occur. Repeated queries mean separately obtained returns, with at most f adversarial wrong whole replies total. At most e parity queries E are allowed; G and V are unrestricted. This result does not assume a single instrument can be read repeatedly to correct a persistent fault.

**Exact worst-case number of reads:**
```text
 N(f,e) = min(3f+2, 4f+2−min(e,2f+1)).
```
With no direct parity at all, the answer is 3f+2 versus 4f+2 in a fixed bank. For a single wrong answer, five adaptive reads suffice without parity, versus six fixed. Up to f allowable parity reads do not improve the minimax total; beyond that, each further allowance saves one read until parity alone attains 2f+1. Arbitrarily adaptive fully uncompressed higher-period clocks are a separate model.

## Two upper bounds

Without E, ask G until all but one phase disagree with more than f G answers. At that stopping time let T be the number of G queries and m the count for the surviving phase. The second largest count n satisfies T−n=f+1, since that discrepancy increases by at most one per query. In particular m≤T−n=f+1. The survivor already spent T−m lies. Knowing b, read V by majority over 2(f−T+m)+1 more replies. The total is 2f+1+2m−T≤3f+2. For the other upper bound use e'=min(e,2f+1) valid E slots and 2f+1−e' slots of each of G and V. The fixed opposite-branch distance is 2f+1 by the cited law, at total cost 4f+2−e'.

## Lower bound: three states already force the optimum

Restrict to the two branches on the three actual states (a,b)=(0,0),(1,0),(1,1). Relabel the G/V outcomes within the used two symbols. The first state has truth pair (0,0); each of the other states flips exactly one coordinate. E reads the OR of the two coordinates. This is a subproblem, so any lower bound here applies also to the full six-state experiment.

If e≥2f+1 the usual two-input adversary forces at least 2f+1 replies: for two opposite states answer alternately from them on each query that distinguishes them, so up through 2f replies both are compatible. Assume e≤2f+1. Start by replying zero to G and V, and one to each E until f such ones have been sent, then zero to further E queries. The false state remains possible. Wait until the first opposite alternative is eliminated. Before that happens both answers to the problem remain possible, so stopping is impossible. At that point let a be the number of one replies on E, b the number of zero replies on E, and x,y the counts of the two direct-coordinate queries; choose x for the coordinate whose alternative was eliminated. Thus b+x=f+1; b≤max(0,e−f). If both alternatives disappeared simultaneously, then b>0, a=f and b+y=f+1, and the length already equals 3f+2−b.

Otherwise keep the false state and the other alternative in contention. Queries of the first coordinate get zero, since that coordinate agrees on the two selected possibilities. On E and the second coordinate, answer one until a total of f ones have been sent, then zero. They are the distinguishing queries for this pair. The false state is always possible; the other survives through f zero replies on those queries. The adversary can therefore require at least (f−a)+(f+1−b−y) further distinguishing replies. Adding the initial a+b+x+y gives 3f+2−b≥3f+2−max(0,e−f), as wanted. If the query strategy runs out of E slots earlier, the second coordinate still allows these replies and the lower bound persists.

This is a finite marked-clock theorem, not an arithmetic lift of any rung. It uses only a parity read and two ternary phase reads, not the uncompressed higher-prime residue table. Small direct minimax checks, including all six states, matched the formula for f=0,…,6 and each cap e:
```js
function ternaryGame(f,E){
 const states=[[0,0],[0,1],[0,2],[1,0],[1,1],[1,2]];
 const ids=states.map(([a,b])=>[b,(b+3-a)%3,a]);
 const M=new Map(),g=new Map();
 const key=d=>d.join(",");
 function norm(D){let best=key(D);for(let j=0;j<3;j++){const v=[...D.slice(j,3),...D.slice(0,j),...D.slice(j+3),...D.slice(3,j+3)].join(",");if(v<best)best=v;}return best;}
 function solve(A,e){
  if(A.slice(0,3).every(x=>x<0)||A.slice(3).every(x=>x<0))return 0;
  const k=e+'|'+norm(A);if(M.has(k))return M.get(k);
  let best=Infinity;
  for(let x=0;x<(e?3:2);x++){
   const ds=[];let feasible=true;
   for(let y=0;y<(x===2?2:3);y++){const B=A.map((d,i)=>d<0?-1:d-(ids[i][x]===y?0:1));if(key(A)===key(B)){feasible=false;break;}ds.push(B);}
   if(feasible)best=Math.min(best,1+Math.max(...ds.map(a=>solve(a,e-(x===2?1:0)))));
  }
  M.set(k,best);return best;
 }
 return solve(Array(6).fill(f),E);
}
for(let f=0;f<=6;f++)for(let e=0;e<=2*f+1;e++){
 const q=ternaryGame(f,e), expected=Math.min(3*f+2,4*f+2-Math.min(e,2*f+1));
 if(q!==expected)throw [f,e,q,expected];
}
```
