# The full shortest-route buffer spectrum of the 59 Gilbreath banks

**FINITE-EXACT.** At the sharp cap of 17 reads, every pair of the 59 optimal banks has a shortest monotone route, by [the all-pairs verification](erdos-gilbreath-two-spare-reads-connect-optimal-banks.md). [Paley](gilbreath-seventeen-slot-shortest-length-versus-visits.md) compared minimum buffer use against shortest length, and [Heraclitus](heraclitus-gilbreath-diameter-shortest-schedule-visit-distribution.md) counted all shortest routes at diameter. Here we count routes for all 1,711 pairs, in one orientation per unordered pair, with each single read addition or deletion counted separately.

**88,768,051 shortest schedules** exist in total. For **every** endpoint pair, the possible full-buffer visit counts on a shortest route form an unbroken integer interval. The number of pairs with respectively 1 through 7 different visit counts is
`173, 425, 546, 389, 149, 27, 2`.
This is a finite no-holes observation, not a claim for arbitrary upward-closed read constraints. The largest multiplicity is **6,832,584** for the unique pair of indices (21,32) in the zero-based published bank order.

| Visits to 17 | Shortest schedules across all pairs |
|---:|---:|
| 0 | 1,651 |
| 1 | 29,500 |
| 2 | 217,284 |
| 3 | 1,101,648 |
| 4 | 4,623,044 |
| 5 | 14,154,240 |
| 6 | 27,154,088 |
| 7 | 28,715,684 |
| 8 | 12,770,912 |

On the eight diameter pairs the subtotal is 51,524,204, agreeing with the separate diameter census.

## Exact recurrence

Fix source A and destination B. A shortest route can only add B\A or remove A\B. For every visited bank X, define the polynomial f_X whose coefficient of z^j counts shortest suffixes from X with j entries to level 17. At B put f_B=1. For each legal next removal add its polynomial, and for each next addition add its polynomial multiplied by z iff the addition enters level 17. A suffix state is acyclic: the symmetric difference with B drops by one at every move. Additions preserve validity; deletions require the exact bank oracle. This counts schedules rather than only the existence of a route or the cheapest number of visits.

## Replay

Run the [all-pairs replay](erdos-gilbreath-two-spare-reads-connect-optimal-banks.md#stronger-result-every-optimal-pair-has-a-shortest-route-at-cap-17) through its definitions of F, marks, pop, and good (and the first block's read oracle). Append:

```js
const byVisits=Array(9).fill(0n), lengths=Array(10).fill(0n), spread=Array(8).fill(0);
let max=0n,arg=[];
function countWays(a,b){
  const memo=new Map();
  function f(x,n){
    if(x===b)return [1n];
    if(memo.has(x))return memo.get(x);
    const out=[];
    function add(q,s){q.forEach((v,i)=>{if(v)out[i+s]=(out[i+s]??0n)+v;});}
    if(n>15) for(let q=x&~b;q;q&=q-1n){
      const y=x^(q&-q);
      if(good(y))add(f(y,n-1),0);
    }
    if(n<17) for(let q=b&~x;q;q&=q-1n)
      add(f(x|(q&-q),n+1),Number(n===16));
    memo.set(x,out);return out;
  }
  return f(a,15);
}
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
  const p=countWays(F[i],F[j]), lo=p.findIndex(x=>x>0n);
  if(lo<0||p.length>9)throw Error("support");
  for(let k=lo;k<p.length;k++)if(!p[k])throw Error("hole");
  spread[p.length-lo]++;
  p.forEach((v,k)=>byVisits[k]+=v);
  const sum=p.reduce((a,b)=>a+b,0n);
  lengths[pop(F[i]&~F[j])]+=sum;
  if(sum>max){max=sum;arg=[];}if(sum===max)arg.push([i,j]);
}
if(String(byVisits)!=="1651,29500,217284,1101648,4623044,14154240,27154088,28715684,12770912"||
   String(spread)!=="0,173,425,546,389,149,27,2"||
   lengths[9]!==51524204n||max!==6832584n||String(arg)!=="21,32")throw Error("census");
```

This census describes legal read-bank routing in a finite inverse model and does not assert a result about actual prime gaps.
