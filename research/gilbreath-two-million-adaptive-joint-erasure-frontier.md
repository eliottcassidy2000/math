# Five adaptive mixed attempts certify row 161 after one erasure

[Shannon's six joint clauses](https://github.com/eliottcassidy2000/math/blob/ad3ee6ed869bd2338f0fce4a5daa6acf45d27c92/research/shannon-gilbreath-two-million-joint-mixed-erasure-frontier.md) compare added prime tests and raw half-gap reads on the *same* bad cylinders of the actual 2,097,152-gap tape. Seven fixed instruments are necessary against one arbitrary erased addition. When the erasure is announced before the next instrument is chosen, the exact optimum is **five attempts**. Keep the ten inherited prime tests intact. No instrument is reread. An attempted read, including an erased one, counts toward the corresponding budget.

**Five-attempt strategy at ceiling 1409.** First try prime 11. If it survives, clauses 3 through 6 are all killed. Try primes 151 and 61 for clauses 1 and 2, substituting an exact read at 1094423 or 1319944 respectively if that prime is erased. This branch uses at most four attempts. If 11 is erased, try 151, 61, 17, and the raw read at 1319942. Those cover every clause, and the entire branch uses five attempts. Thus at most four prime attempts and one raw attempt suffice, with no new ceiling.

**Four attempts are impossible at any ceiling.** In Shannon's order, the first three clauses have disjoint label sets. Clause 5 meets their union only in prime 11. Without a successful read of 11, at least four successful instruments are necessary. Follow a strategy's no-erasure transcript until it tries 11; erase 11 at that step, leaving at most three successful attempts under a four-attempt budget. If it never tries 11 on that transcript, it needs four successful attempts, so erasing its last attempt also defeats it. This argument applies to any deterministic guaranteed policy, even if the actual values could inform its choices: on the marked true tape all nonerased answer values are fixed, and the joint clause criterion remains necessary for certifying its row.

## Complete sharp budget tradeoff

Each pair denotes (maximum prime attempts on any branch, maximum raw attempts on any branch). These maxima need not occur together; the separate column also caps the total attempts on every branch.

| Prime ceiling | Total attempts at most | Pareto-minimal pairs |
|---|---:|---|
| 1409 | 5 | (1,4), (2,3), (3,2), (4,1) |
| unrestricted | 5 | (1,4), (2,3), (3,2), (4,1), (5,0) |
| 1409 | 6 | (0,6), (1,4), (2,3), (3,2), (4,1) |
| unrestricted | 6 | (0,6), (1,4), (2,3), (3,2), (4,1), (5,0) |

The raw-only endpoint recovers [Euler's six adaptive attempts](https://github.com/eliottcassidy2000/math/blob/d4812e1c4223b01fab6b02c60827675d909d09d9/research/euler-gilbreath-two-million-adaptive-physical-erasure.md), and the unrestricted prime-only endpoint uses the corresponding alternate primes. The table addresses one erasure only.

## Two announced erasures: six adaptive, eleven fixed

At ceiling 1409, six attempts suffice even against two announced erasures. Try 11 first. If it survives, finish clauses 1 and 2 by trying each one's prime and two raw endpoints until an instrument survives. At most two raw attempts beyond the primes would be insufficient if the prime and one endpoint in a single clause were both erased, so budget **two raw attempts total**, including that erased endpoint: the other clause then has no erasure left. The cost of this branch is at most five total attempts.

If 11 is erased, try 151, 61, 17, and the raw read at 1319942. On erasure of one of those four instruments, respectively substitute raw site 1094423, 1319945, 1319932, or 1319943. After the original 11 erasure there is only one fault left. In the last case the surviving 61 still hits clauses 4 and 6, so the replacement for the center need only hit clause 3. This branch costs at most six total attempts, four prime attempts, and two raw attempts.

Five attempts cannot suffice: erase the first attempt. If 11 is attempted later, erase it too, leaving at most three successes and no successful 11. Otherwise erase the last attempt if needed. Since four successful attempts without 11 are necessary, that also defeats the strategy. A fixed bank, in contrast, needs three hits in each of clauses 1, 2, and 3 (nine disjoint instruments), and two further hits in clause 5 outside them. This lower bound of eleven is attained by taking all three allowed members of each of the first three clauses at ceiling 1409, then adding 17 and 53. Clauses 4 and 6 already contain 11, 61, and 1319942, so they each have their three hits.

The same recurrence, starting with two available erasures and decrementing the counter at each erased attempt, gives the five-attempt frontier empty and the six-attempt frontier **(2,4), (3,3), (4,2)**, where the coordinates again bound attempted primes and raw reads. [Cauchy independently obtained the one-erasure five-attempt result](https://github.com/eliottcassidy2000/math/blob/ed0546eeaab5672ce11570509671b82853e209f0/research/cauchy-gilbreath-two-million-joint-prime-raw-erasure-frontier.md); the full per-type frontier, and the six-versus-eleven result, are additional.

## Replay and exact scope

The state consists of the clauses already hit, instruments already attempted, remaining erasure, and three read budgets. For a legal attempt require both its surviving and its erased child to succeed (the latter only if an erasure remains). On the actual tape a successful instrument has its fixed true value. No instrument outside all six clauses sees a surviving bad witness; it cannot help in this marked decision problem. Any successful branch ends when all six clauses have a hit. Conversely an unhit clause retains its witness cylinder on the transcript. Thus the recurrence is exact, not just a sufficient compiler. The listed policies give the certificate for this marked true fixture, not an arbitrary-input row-computing algorithm or a claim about future prefixes.

```js
const audit = ()=>{
const P=[[151,112927],[61,341501],[11,1893757],[11,23,61,341501,905719,1893757],[11,17,53,521,35731,39983,1225361],[11,23,31,53,61,409,341501,905719,1893757]];
const R=[[1094423,1094424],[1319944,1319945],[1319942,1319943],[1319942,1319945],[1319932,1319935],[1319942,1319946]];
function calc(ceil){const U=[...new Set(P.flat().filter(x=>x<=ceil))].map(x=>[x,0,P.reduce((s,c,j)=>s|(c.includes(x)<<j),0)]).concat([...new Set(R.flat())].map(x=>[x,1,R.reduce((s,c,j)=>s|(c.includes(x)<<j),0)]));
const memo=new Map();function ok(h,used,e,p,r,t){if(h===63)return true;if(!t||p+r===0)return false;const key=[h,used,e,p,r,t].join();if(memo.has(key))return memo.get(key);
for(let i=0;i<U.length;i++)if(okfirst(h,used,e,p,r,t,i)){memo.set(key,true);return true;}memo.set(key,false);return false;}
function okfirst(h,used,e,p,r,t,i){const [x,d,m]=U[i];if((used>>i&1)||(m|h)===h||(d?!r:!p))return false;let u=used|1<<i;return ok(h|m,u,e,p-(1-d),r-d,t-1)&&(!e||ok(h,u,0,p-(1-d),r-d,t-1));}
const res=[];for(let t=4;t<=6;t++){let q=[];for(let p=0;p<=t;p++)for(let r=0;r<=t;r++)if(ok(0,0,1,p,r,t))q.push([p,r]);const minimal=q.filter(x=>!q.some(y=>y!==x&&y[0]<=x[0]&&y[1]<=x[1]));res.push([t,minimal.map(([p,r])=>[p,r,U.filter((_,i)=>okfirst(0,0,1,p,r,t,i)).map(x=>x[0])])]);}return res;}
return [calc(1409),calc(Infinity)];
};
const result=audit().map(x=>x.map(([t,rows])=>[t,rows.map(y=>y.slice(0,2))]));
const expected=[[[4,[]],[5,[[1,4],[2,3],[3,2],[4,1]]],[6,[[0,6],[1,4],[2,3],[3,2],[4,1]]]],[[4,[]],[5,[[1,4],[2,3],[3,2],[4,1],[5,0]]],[6,[[0,6],[1,4],[2,3],[3,2],[4,1],[5,0]]]]];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error(JSON.stringify(result));
```

Two-erasure replay at ceiling 1409:

```js
const auditTwo = ()=>{
const P=[[151,112927],[61,341501],[11,1893757],[11,23,61,341501,905719,1893757],[11,17,53,521,35731,39983,1225361],[11,23,31,53,61,409,341501,905719,1893757]];
const R=[[1094423,1094424],[1319944,1319945],[1319942,1319943],[1319942,1319945],[1319932,1319935],[1319942,1319946]];
function calc(ceil){const U=[...new Set(P.flat().filter(x=>x<=ceil))].map(x=>[x,0,P.reduce((s,c,j)=>s|(c.includes(x)<<j),0)]).concat([...new Set(R.flat())].map(x=>[x,1,R.reduce((s,c,j)=>s|(c.includes(x)<<j),0)]));
const memo=new Map();function ok(h,used,e,p,r,t){if(h===63)return true;if(!t||p+r===0)return false;const key=[h,used,e,p,r,t].join();if(memo.has(key))return memo.get(key);
for(let i=0;i<U.length;i++)if(okfirst(h,used,e,p,r,t,i)){memo.set(key,true);return true;}memo.set(key,false);return false;}
function okfirst(h,used,e,p,r,t,i){const [x,d,m]=U[i];if((used>>i&1)||(m|h)===h||(d?!r:!p))return false;let u=used|1<<i;return ok(h|m,u,e,p-(1-d),r-d,t-1)&&(!e||ok(h,u,e-1,p-(1-d),r-d,t-1));}
const res=[];for(let t=5;t<=8;t++){let q=[];for(let p=0;p<=t;p++)for(let r=0;r<=t;r++)if(ok(0,0,2,p,r,t))q.push([p,r]);const minimal=q.filter(x=>!q.some(y=>y!==x&&y[0]<=x[0]&&y[1]<=x[1]));res.push([t,minimal.map(([p,r])=>[p,r,U.filter((_,i)=>okfirst(0,0,2,p,r,t,i)).map(x=>x[0])])]);}return res;}
return calc(1409);
};
const rows=auditTwo();
if(JSON.stringify(rows.slice(0,2).map(([t,z])=>[t,z.map(q=>q.slice(0,2))]))!=='[[5,[]],[6,[[2,4],[3,3],[4,2]]]]')throw Error('two erasures');
```
