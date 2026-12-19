# The exact span window behind twelve optimal Gilbreath reads

**FINITE-EXACT.** Keep the 7-wheel and the cap-ten frontier with target span 292. [Weil's threshold theorem](weil-gilbreath-span-threshold-optimal-fourteen-reads.md) priced the particular bit “span ≥292” at fourteen third-row reads; [the exact-span census](weil-gilbreath-all-eight-optimal-trusted-span-banks.md) found eight twelve-read optima. Here is the exact span relaxation for each of the eight, and the impossibility of retaining twelve reads with any single one-sided span threshold.

For a bank, call an interval safe if it contains 292 and the corresponding interval-membership bit, when true, leaves only the two reference tapes. All spans are even. Every one of the eight banks has a rival at **294**. In the published order, banks 1 and 3 have their nearest smaller rival at **284**; all other banks have a rival at **290**. Consequently the widest inclusive integer span windows are:
```
banks 1 and 3: 285 ≤ span ≤ 293
other banks:   291 ≤ span ≤ 293
```
In particular the two best banks tolerate six units of downward span slack (allowing 286,288,290 as well as 292), but none tolerates two units upward. No interval accepting either side without bound can realize the twelve-read optimum. Any bank that works with a promised span window containing 292 must also work with exact span 292, so the known eight-bank list makes these statements global among size-twelve banks, not just counterexamples to a selected bank. With a trusted interval bit and a matching twelve-read bank, no exact numerical span is needed.

The zero-based bank lists are in the linked census. In that order, the following are explicit smaller and larger rivals (46 half-gaps each):

| Bank | Smaller rival | Larger rival |
|---|---|---|
| 1 | 284: `1512123133543335421324323154515451515423435451` | 294: `1512123133543335423345454515451515451512343215` |
| 2 | 290: `3151215151543353421354354351234321515451515451` | 294: `1512123133543335423345454515451515451512343215` |
| 3 | 284: `1512123133543335421324323154515451515423435451` | 294: `1512123133543335423345454515451515451512343215` |
| 4 | 290: `1321531324234215432315451542451512154354545451` | 294: `1512123133543335423345454515451515451512343215` |
| 5 | 290: `1321531324234215432454321515451512154354545451` | 294: `1512123133543335423345454515451515451512343215` |
| 6 | 290: `3151215151543353421354354351234321515451515451` | 294: `1512151321543335423345454515451515451512343215` |
| 7 | 290: `1515454543543515133233432151512345154321323451` | 294: `1512151321543335423345454515451515451512343215` |
| 8 | 290: `1515454543543515133233432151512345154321323451` | 294: `1512151321543335423345454515451515451512343215` |

## Independent replay (JavaScript)

A memoized prefix search with exact terminal span tests the finitely many intervening even values. The state comprises prefix length, accumulated span, the last three half-gaps, and the wheel residue masks. Nothing else influences a continuation. At nonreference terminal span, any completed candidate is already a rival.

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], B=[[1,10,12,14,15,16,26,28,31,34,38,42],[1,10,12,14,15,16,26,30,31,34,38,42],[1,10,12,14,16,19,26,28,31,34,38,42],[1,10,12,15,18,23,28,29,31,34,38,42],[1,10,12,18,19,23,28,29,31,34,38,42],[2,10,12,14,15,16,26,30,31,34,38,42],[2,10,12,15,18,23,28,29,31,34,38,42],[2,10,12,18,19,23,28,29,31,34,38,42]];
const d=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=d(d(d(d(O).map(x=>x/2))));
const T=Array.from({length:216},(_,t)=>Array.from({length:6},(_,x)=>
    d(d(d([t/36|0,(t/6|0)%6,t%6,x])))[0]));
function has(bank,N){
  const pin=new Set(bank), dead=Array.from({length:47},()=>new Set());
  function f(j,s,t,a,b,c){
    if(j===46)return s===N;
    const key=(((s*216+t)*8+a)*32+b)*128+c;
    if(dead[j].has(key))return false;
    for(let x=1;x<=5;x++){
      if(j>=3&&pin.has(j-3)&&T[t][x]!==W[j-3])continue;
      const h=s+2*x,r=45-j;
      if(h+2*r>N||h+10*r<N)continue;
      const u=a|1<<(h%3),v=b|1<<(h%5),w=c|1<<(h%7);
      if(u!==7&&v!==31&&w!==127&&f(j+1,h,(6*t+x)%216,u,v,w))return true;
    }
    dead[j].add(key);return false;
  }
  return f(0,0,0,1,1,1);
}
for(let i=0;i<8;i++){
  const lo=i===0||i===2?284:290;
  if(!has(B[i],lo)||!has(B[i],294))throw Error("witness "+i);
  for(let s=lo+2;s<292;s+=2)if(has(B[i],s))throw Error("nearer rival");
}
```

This window theorem is conditional on the prescribed row reads and wheel model. It is not a result on actual consecutive primes.
