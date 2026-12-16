# The smallest wheel-crossing collars return to the low Gilbreath wall

**PROVED** wheel-width and bottleneck count; **FINITE-EXACT** all marked phases of the two specified greedy tapes, with an invariant extending the answer to every later depth. No claim about consecutive primes.

## From the failed collar to the smallest repair

The [6/12 cutoff](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md) and [fixed-trace inverse Pascal test](https://github.com/eliottcassidy2000/math/blob/e6dd3581c0bf12d3c39f1bcf037396d63549b012/research/gilbreath-inverse-pascal-fixed-trace-wheel-state.md) treat a two-letter alphabet. Here we first widen it just enough to cross the wheel, then ask whether the old low wall returns. The mechanism is not inverse Pascal on the widened inputs: it recovers XOR only after a finite integer transient.

Let P consist of r distinct primes greater than max(3,r), W be their product, and m a normalized position, so a physical move by 6a is m→m+a. Normalize actual endpoints by multiplying by 6^{-1} mod W. The forbidden integers are multiples of one of P. Among r+1 consecutive positions every prime can forbid at most one; no run of r+1 is entirely forbidden. There are exactly r! fully forbidden runs of length r per W-period: their covering primes must be bijective, CRT gives one starting residue per assignment, and the two shoulders are open by the no-(r+1)-run fact. Thus every unbounded path of allowed endpoints has to use a jump ≥r+1 at each full such run. The greedy path of all open positions attains this cap, with exactly r! maximal jumps per spatial period. In the boundary picture, the r blocked columns and their two open shoulders give one forced interval; the interiors of these full-run intervals are disjoint. A path with jumps ≤r+1 has no choice about the edge crossing one of them.

Thus a maximum gap of 24 is necessary and sufficient for an infinite path on the 5·7·11 wheel; on the 5·7·11·13 wheel the sharp maximum is 30. This minimizes the *maximum* gap, not the number of distinct letters used.

## Exact wall return on the greedy lifts

Start with physical gap 4, followed by the greedy wheel tape, marked so its first choice is 6. A phase is the normalized endpoint just after 4; the previous endpoint is that phase minus 4/6 mod W. Take the initial odd wall in {1,3,5,7}. The first two drivers are 4 and 2, synchronizing all four inputs to 1 at depth 2. In the table, the cap and the no-hot tally refer to the reference initial wall 1 (the depth-0 value differs for other histories; the synchronized tail does not).

| Wheel | marked phases | gap counts, starting at 6, per spatial period | first interior row in {0,6} | max wall | last wall >3 |
|---|---:|---|---:|---:|---:|
| 5·7·11 | 96 | 135,71,28,6 | 10 | 15 | 12 (phase 326) |
| 5·7·11·13 | 960 | 1485,845,394,132,24 | 12 | 21 | 14 (phase 3323) |

On the two wheels, respectively 54 and 437 marked phases never get hot. At depth 13 or 15 respectively, every marked phase has interior entries in {0,6}, seam driver in {2,4}, and wall in {1,3}. Those three conditions are forward invariant: the interior evolves by neighboring XOR after dividing by 6; a sibling 0 leaves the driver, a sibling 6 swaps the two drivers; the odd wall is reset by 2 or swapped by 4. Therefore the finite replay certifies an infinite low wall **on these synthetic greedy tapes**. It cannot bound the incoming prime-2 ancestry, or certify any one long window of actual consecutive primes.

The binary tail also has a uniform clock bound: on an n=2^a m site row (m odd), the shift has annihilator (X^m−1)^(2^a). After 2^a neighbor-XOR iterations its (X−1)-primary factor dies. If m divides 2^b−1, X^m−1 splits over F_(2^b), and on the other primary factors neighbor XOR has order dividing 2^a(2^b−1). This puts the two binary tails into periods dividing 240 and 262080 from depths 26 and 76, respectively. Over any such period the XOR sum of successive rows vanishes: multiply the geometric sum for D=I+S by D−I=S, which is invertible. In particular the seam driver returns too. Each phase either sees a driver 2, which resets it, or sees only driver 4, which returns the wall because the stated periods are even. Thus the switched boundary needs at most one additional period to lock to this clock.

## Standalone exact replay

```js
function test(P,expect){
  const W=P.reduce((a,p)=>a*p,1), ok=x=>P.every(p=>x%p!==0);
  const inv=Array.from({length:W},(_,i)=>i).find(i=>6*i%W===4);
  const R=Array.from({length:W},(_,i)=>i).filter(ok), n=R.length;
  const G=R.map((r,i)=>(R[(i+1)%n]-r+W)%W);
  const histogram=Array(P.length+1).fill(0);
  for(const a of G) histogram[a-1]++;
  const I=R.map((r,i)=>i).filter(i=>G[i]===1&&ok(R[i]-inv));
  let row=G.map(a=>6*a), d=I.map(()=>4), w=I.map(()=>1);
  let cap=1, last=-1, firstBinary=-1, witnesses=[];
  const hot=new Set();
  const finish=expect[5]+1;
  for(let t=0;t<=finish;t++){
    if(firstBinary<0&&row.every(a=>a===0||a===6)) firstBinary=t;
    for(let k=0;k<I.length;k++) {
      cap=Math.max(cap,w[k]);
      if(w[k]>3){
        hot.add(I[k]);
        if(t>last){last=t;witnesses=[]}
        witnesses.push(R[I[k]]);
      }
    }
    if(t===finish)break;
    w=w.map((a,k)=>Math.abs(a-d[k]));
    d=d.map((a,k)=>Math.abs(a-row[I[k]]));
    row=row.map((a,i)=>Math.abs(a-row[(i+1)%n]));
  }
  if(row.some(a=>a!==0&&a!==6)||d.some(a=>a!==2&&a!==4)
        ||w.some(a=>a!==1&&a!==3))throw Error("tail lock");
  const got=[n,histogram,I.length,firstBinary,cap,last,witnesses,I.length-hot.size];
  if(JSON.stringify(got)!==JSON.stringify(expect))throw Error(JSON.stringify(got));
}
test([5,7,11],[240,[135,71,28,6],96,10,15,12,[326],54]);
test([5,7,11,13],[2880,[1485,845,394,132,24],960,12,21,14,[3323],437]);
```
