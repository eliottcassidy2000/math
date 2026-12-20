# Higher fault budgets on the two-cut row-174 decision

Use the [two same-sign critical cuts and four legal swap worlds](https://github.com/eliottcassidy2000/math/blob/162b5b312d9cc3be958488154f01e576d4b2/research/shannon-gilbreath-eight-million-same-sign-two-cut-noisy-sum-separation.md). The full row is good iff neither cut moves. This follows also from the [two-bit full-prefix proof](https://github.com/eliottcassidy2000/math/blob/1f3ef71e153647e20ebe9a01cb79a8b83ffb5f88/research/euler-eight-million-two-interval-bits-sharp-row174.md). Each cut has a bank of distinct intervals to neutral anchors, which read just its local yes/no value. The cross interval reports a signed difference with three possible exact values. Use each physical interval at most once.

For t≥1 silent lies and no erasures an exact cross report gives a strategy using at most **3t+1** intervals, assuming sufficiently many neutral partners per cut. For binary reports the corresponding upper bound is **3t+2**. With e≥1 announced erasures a uniform bound **3t+2+e** holds in either format. At t=0 the answer is 2+e. The exhaustive recursion below proves sharpness simultaneously for 0≤t≤4 and 0≤e≤2; claims for larger parameters here are upper bounds.

## Why the extra exact value saves one query

Query the cross interval first. Keep its exact, reference-centered difference, scaled so that the only legitimate answers are −1,0,+1. A zero response forces a bad tape with just one moved cut to have spent a lie. If the response is zero, acquire t matching neutral answers at each cut; the double swap sees at least 2t such answers as lies, so it too is excluded. If the response is +1 or −1, exactly one of the two single swaps remains at its full lie budget; acquire t+1 matching neutral answers for that swap's cut and t for the other. The double swap is excluded as well. A response outside the honest alphabet spends a lie on every tape; use the two separate cut tests with budget t−1.

Each strategy rejects as soon as the reference hypothesis exceeds its own lie budget, and accepts as soon as all bad flags are impossible. On any undecided transcript with a zero cross answer, the actual tape permits at most t nonmatching neutral answers, so the limit is 1+2t+t. With a nonzero cross answer it permits at most t−1, giving limit 1+(2t+1)+(t−1). The argument works for every legal tape because all queried cut-to-neutral reports depend only on the two cut flags. If the cross answer is reduced to match/nonmatch, a nonmatch can be genuine on either single swap, necessitating t+1 matching neutral answers at both cuts in this simple strategy, one more in total. With erasures, bypass the cross report and collect t+1 matching neutral answers at both cuts; reject on more than t nonmatches. At most 3t+2 nonerased answers and e erased attempts suffice.

## Lower-bound replay with arbitrary endpoints

On the four explicit swap tapes, every interval avoiding both cuts has a constant truthful response, each one-cut interval reports its one swap flag, and only the one exact cross interval can see both. For the binary lower bound we can grant the ability to use the strongest binary partition of the cross answers at the time of query. Such a partition, up to complementation and constant choices, either separates the zero class from both nonzero classes, or singles out one of the two nonzero classes. The latter two are included below. Other binary queries give no more than the full one-cut flag. Grant unbounded one-cut intervals, so the minimax lower bound does not rely on the finite anchor inventory. A reply outside the truthful alphabet on any queried row is no more useful to the adversary than an answer inside: it charges a lie to every tape, giving a subset of candidates with no extra resources.

```js
const one=[[0,0,1,1],[0,1,0,1]], cross=
 [[[0,1,1,0],[0,1,0,0],[0,0,1,0]],[[0,1,-1,0]]];
function solve(t,e,rich){
 let M=new Map;
 function f(c,k,e,b){
  if(c[0]>t||c.slice(1).every(x=>x>t))return true;
  if(b<=e)return false;
  let key=[...c,k,e,b].join();
  if(M.has(key))return M.get(key);
  const opts=k?[...one,...cross[rich]]:one;
  for(let i=0;i<opts.length;i++){
   const K=k-(i>=2),q=opts[i];
   if(e&&!f(c,K,e-1,b-1))continue;
   if([...new Set(q)].every(x=>f(c.map((v,s)=>Math.min(t+1,v+(q[s]!==x))),K,e,b-1))){
     M.set(key,true);return true;
   }
  }
  M.set(key,false);return false;
 }
 let n=1;while(!f([0,0,0,0],1,e,n))n++;
 return n;
}
for(let t=0;t<=4;t++)for(let e=0;e<=2;e++)
 for(let j=0;j<=1;j++){
  const want=t===0?2+e:3*t+2+e-(j===1&&e===0);
  if(solve(t,e,j)!==want)throw Error([t,e,j]);
 }
```

The two flags are a coarse coordinate system for this final-prefix observation problem. This does not supply an all-prefix recurrence for prime gaps.
