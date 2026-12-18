# The first touching Gilbreath receipt needs incoming unsigned heights

The [21 touching mixed-width receipts](https://github.com/eliottcassidy2000/abstract-structures/blob/0e419047335d335df8b4fd62564afe742234dea8/research/gilbreath-packed-15-phase-fault-prime-chain-through-2999999.md) use an exact incoming edge and branch on its integer cap and last crossing of each height. Can the exact integer edge be replaced by its full ordered parity tape and its entire old height skyline?

**No, as a composable state in the integer-edge model.** At the actual first join 353917, keep the full parity tape, the full skyline (including cap 8), and the actual next half-gap 2. One parity-preserving change, from 3 to 5 at incoming depth zero, already changes the next cap from 6 to 8. Among all integer lifts with that same observed state, the actual next cap requires exactly **six named old-height reads**, and the whole next skyline exactly **nine**. This is anchored at the actual prime edge, but its competing lifts are abstract integer edges, not asserted to be other consecutive-prime edges.

## Exact transition and witness

Use zero-indexed depths and write the old right edge as (a). The update from a new half-gap (g) is (b_0=g, b_{j+1}=|b_j-a_j|). The old skyline (L_h) is the last depth with `a[j] ≥ h`, for `h ≥ 2`, or absent if none. The exact mixed-width receipt's height cutoffs are functions of (L_h) together with the phase tape and the independently supplied opposite caps; this is why the proposed summary is sufficient to **check** one receipt with those caps supplied. The obstruction below is to using it as the **state that constructs the next integer input**.

At 353917 the old cap is 8, its last nonbinary depth is 13, and depths 0 through 13 are
```
3 4 0 1 0 0 8 5 4 4 4 3 2 2
```
Its `L_2, …, L_8` are `13,11,10,7,6,6,6`. Changing the first height 3 to 5 leaves this entire vector, all parity bits, and the whole binary suffix unchanged. Applying the actual next half-gap ((353921-353917)/2=2) yields:
```
actual: 2 1 3 3 2 2 2 6 1 3 1 3 0 2 0
alias:  2 3 1 1 0 0 0 8 3 1 3 1 2 0 2
```
Both are binary at the following depth, and remain binary thereafter. Thus cap 6 versus 8 is an exact discrepancy, not a difference in an approximate cutoff. The two new parity tapes still agree: at every integer update, subtraction and absolute difference agree with XOR modulo two.

## Sharp named reads at the actual values

At each depth (i), the skyline requires
```
max({0} ∪ {h : L_h = i}) ≤ a_i ≤ max({1} ∪ {h : L_h ≥ i}).
```
These intervals are sufficient as well as necessary: no larger-height crossing can occur later than declared, and every declared last crossing is hit. Intersect independently with the known parity. After the last nonbinary depth, parity fixes every entry. The only ambiguous coordinates at 353917 are (0,1,2,3,4,5,8,9,12). Their complete Cartesian product has 180,000 lifts. A fixed bank of actual-value readings rules out all bad lifts iff it hits every support of a discrepancy from the actual edge. The exact enumeration gives:

| Observation to certify | Bad lifts | Unique smallest depth bank |
|---|---:|---|
| Next cap | 101,484 | 0,1,2,3,4,5 |
| Next skyline | 163,272 | 0,1,2,3,4,5,8,9,12 |

These are fixed named reads certifying the actual output in the stated model, not query lower bounds for finding an already public prime or recreating a known edge from all earlier primes. For comparison, at the starting anchor 299993 (not a touching join), the same model has just four lifts. With the next actual half-gap 7, all four give the same cap, while one changes the skyline; exactly the read at depth 2 certifies it.

## Phase-only cutoffs overextend two actual receipts

Replayed the 21-block chain with the source algorithm, retaining the actual old cap, opposite cap, and phase witness array. For the first rejected candidate at each of the 20 nonterminal anchors, replaced only the old cutoff vector by all `−1`. The next candidate falsely passes the *modified certificate* at exactly two anchors:

| Anchor | Maximal accepted source length | Next test length | Ends of modified witness blocks | Exact last-layer cutoff |
|---:|---:|---:|---|---:|
| 525397 | 6137 | 6138 | 6207,12383,18623,24831,31007,37247,43423 | 43449 |
| 679891 | 18304 | 18305 | 18335,36671,55039 | 55104 |

To reproduce, in the linked source's `if(t===L)break` branch, rerun the greedy loop with `j=t+d` in place of `j=Math.max(t,last[h])+d`, without changing `H` or `next`. Both exact failures occur at the last height (2), but earlier integer cutoffs are what delay the subsequent witness blocks. The 21st block ends at the sieve horizon, so it has no first rejected test. These are failures of the shortened receipt, not failures of the Gilbreath apex: the verified original chain already covers those two appends in its following blocks.

The verifier below sieves the actual inputs, independently constructs the edge by literal absolute differences, enumerates the complete lift boxes, and checks the minimum hitting sets. It does not need the packed implementation or any prime-distribution assumption.

```js
function check(limit,target, want) {
  const sieve=new Uint8Array(limit+1), p=[];
  for(let q=2;q<=limit;q++)if(!sieve[q]){
    if(q>2)p.push(q); for(let j=q*q;j<=limit;j+=q)sieve[j]=1;
  }
  const k=p.indexOf(target), g=(p[k+1]-p[k])/2;
  let a=new Int32Array(k+1), b=new Int32Array(k+1);
  for(let i=1;i<=k;i++){
    b[0]=(p[i]-p[i-1])/2;
    for(let j=1;j<i;j++) b[j]=Math.abs(b[j-1]-a[j-1]);
    [a,b]=[b,a];
  }
  const tail=(a)=>{let h=0;for(let i=0;i<a.length;i++)if(a[i]>1)h=i+1;return h;};
  const hot=tail(a), last=[];
  for(let i=0;i<hot;i++)for(let h=2;h<=a[i];h++)last[h]=i;
  const work=Array.from(a.slice(0,hot));
  const D=work.map((v,i)=>{
     let lo=0,hi=1;
     for(let h=2;h<last.length;h++){
       if(last[h]===i)lo=h;
       if(last[h]>=i)hi=h;
     }
     let d=[];for(let w=lo;w<=hi;w++)if(w%2===v%2)d.push(w);
     return d;
  });
  const opt=D.map((w,i)=>w.length>1?i:-1).filter(i=>i>=0);
  const bit=Array(hot).fill(0);opt.forEach((i,j)=>bit[i]=1<<j);
  function update(){
     let v=g,result=[];
     for(let i=0;i<=k;i++){
       if(i>=hot&&v<=1)return result;
       for(let h=2;h<=v;h++)result[h]=i;
       if(i<k)v=Math.abs(v-(i<hot?work[i]:a[i]));
     }
     return result;
  }
  const truth=update(), capMasks=new Set(), skylineMasks=new Set();
  let sum=0, capBad=0, skylineBad=0;
  function scan(i,m){
    if(i===hot){
      sum++;const r=update();
      if(r.length!==truth.length){capBad++;capMasks.add(m);}
      if(r.join(",")!==truth.join(",")){skylineBad++;skylineMasks.add(m);}
      return;
    }
    for(const y of D[i]){work[i]=y;scan(i+1,m|(y!==a[i]?bit[i]:0));}
  }
  scan(0,0);
  function minHits(family){
    let best=Infinity, out=[];
    for(let m=0;m<(1<<opt.length);m++){
      if(Array.from(family).some(r=>!(r&m)))continue;
      const indices=opt.filter((_,j)=>(m>>j)&1);
      if(indices.length<best){out=[];best=indices.length;}
      if(indices.length===best)out.push(indices);
    }
    return out;
  }
  const result=[p[k+1],g,hot,sum,capBad,skylineBad,minHits(capMasks),minHits(skylineMasks)];
  if(JSON.stringify(result)!==JSON.stringify(want))throw Error(JSON.stringify(result));
  return result;
}
console.log(check(300007,299993,[300007,7,4,4,0,1,[[]],[[2]]]));
console.log(check(353921,353917,[353921,2,14,180000,101484,163272,[[0,1,2,3,4,5]],[[0,1,2,3,4,5,8,9,12]]]));
```
