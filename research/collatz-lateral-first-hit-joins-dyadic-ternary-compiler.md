# Lateral first-hit joins need no extra ternary digits

**Result.** Extend the [20-step two-sided compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) by allowing a smaller seed to meet the orbit after an ascent. Its certified periodic family for n≥25 has density **2,878,939,103 / 2,902,376,448 = 99.192477…%**, up from 98.60945%. Neither compiler covers all seeds. This uses strictly contracting lateral charts; equal-slope and carry-only receipts are not counted.

## Exact composition and the first-hit boundary

For a guarded forward prefix of i shortcut steps, s odd, write its landing as y=(3^s n+B)/2^i. Take a reverse word of j steps from y with u odd predecessor moves, so its source is m=(2^j y-C)/3^u. We restrict to u≤s. Within this restriction, a net slope below one forces j<i. On the entire forward class mod 2^T, T≥i, changing n by 2^T changes y by 3^s·2^(T-i), which is divisible by 3^u. Thus the reverse word's terminal divisibility, and by it every prefix's divisibility, is invariant across this dyadic class. The reverse moves are x→2x and x→(2x−1)/3; the latter is automatically odd when integral.

On a legal class write m=(Qn+E)/2^i with Q=3^(s-u)2^j. Then Q<2^i and for every n>max(E/(2^i−Q),−E/Q,0) we have 0<m<n. Checking positivity only at the returned seed suffices, as no forward Collatz arrow from positive ever hits a nonpositive site; equivalently a nonpositive reverse intermediate cannot become positive later. Two merges at the same landing certify the same eventual behavior. Compare both sources in the same height chart, not their steps at unrelated times; see the [archived signed-area chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_same_seed_area_unit_contacts_20261209.md).

Only inspect forward misses: their coefficient 3^s/2^i has not crossed below one anywhere through T, and within our restriction any contracting return must have j<i. Since j≤19, retaining u≤s is what makes this bank entirely dyadic. In the tree of ternary valuation choices this selects the branches that use only the prime-power depth already supplied by the ascent; as in a Ferrers/Zeckendorf guarded address one keeps the first-hit mark as well as the row indices. Prune if even filling the remaining allowable slots with the most contracting move (factor 2/3) cannot reach the slope boundary. This is an exact prefix test like the [Gilbreath Young boundary](https://github.com/eliottcassidy2000/math/blob/3f173cb6e00673a6a7c53895c369d97ed83d3c92/research/gilbreath-cap-two-first-hit-phase-transfer.md), not a prime-gap estimate.

The census finds 11,458 of 27,328 forward-miss dyadic classes with such a join, all with sufficient cutoff at most 16. Every remaining miss must satisfy the untouched reverse compiler's ternary miss. CRT gives missing density (15,870/2^20)·(283,552/3^12). No claim is made that all surviving classes lack other joins.

Example: 63 is already three odds at the start (so no theorem can force an earlier crossing on every seed). Yet the shortcut path from 63 hits 182 in eight steps, and 47 hits 182 in six. This receipt lifts on the whole class 63 mod 256, not just mod 2^20: 63+256k and 47+64k meet at 182+243k (k≥0).

## Putting these joins on the two table rails

The [signed table construction](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/collatz-signed-modular-table-wedge-carry-law.md) uses physical arc/table labels 4n+1 for the plus rail and 4n−1 for the minus rail (one outgoing arrow per seed), sharing zero at mod 1. The same marked integer product glues neighboring square tables since consecutive full-map moduli are coprime. The plus cycle uses 5,17,9; the sizes 3,15,7 label the minus tables at the same sites. The minus arrows begin 3→7→3, 11→31, 15→7. A lateral join in the proof overlays two routes meeting at one site: it does not add an extra outgoing edge to that site. The two legs of the 63 example meet at the plus table mod 729. A shortcut odd step is two full-map arrows, so the shortcut census does not change the outdegree of the original table graph.

## Integer replay

```js
function run(T,J){
 let miss=0,yes=0,caps=0,witness;
 const D=2**T, P=Array.from({length:T+1},(_,j)=>3**j);
 for(let r=1;r<D;r+=2){
 let n=r+D,x=n,s=0,steps=[];
 for(let i=1;i<=T;i++){
 if(x%2){s++;x=(3*x+1)/2}else x/=2;
 if(P[s]<2**i)break;
 steps.push([x,s]);
 }
 if(steps.length!==T)continue;miss++;
 let best=Infinity,bw;
 for(let i=2;i<=T;i++){
 const [x,s]=steps[i-1];
 function dfs(y,j,u,word){
 if(!Number.isSafeInteger(y))throw Error('intermediate precision');
 const Q=P[s-u]*2**j, dd=2**i;
 if(Q<dd){
 const B=y*dd-Q*n;
 if(![B,y*dd,Q*n].every(Number.isSafeInteger))throw Error('prec');
 const h=Math.max(0,Math.floor(B/(dd-Q)),Math.floor(-B/Q));
 if(h<best){best=h;bw=[i,j,u,word]}
 }
 if(j>=J||j+1>=i)return;
 const rem=Math.min(J-j,i-1-j,s-u);if(P[s-u-rem]*2**(j+rem)>=dd)return;
 dfs(2*y,j+1,u,word+'0');
 if(u<s && y%3===2)dfs((2*y-1)/3,j+1,u+1,word+'1');
 }
 dfs(x,0,0,'');
 }
 if(isFinite(best)){yes++;caps=Math.max(caps,best);witness??=[r,best,bw]}
 }
 return {miss,yes,caps,witness};
}
const R=run(20,19);
if(R.miss!==27328||R.yes!==11458||R.caps!==16)throw Error('census');
const d=2n**20n*3n**12n,m=15870n*283552n;
if((d-m)*2902376448n!==d*2878939103n)throw Error('density');
```
