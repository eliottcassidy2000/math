# Full 32-label Euler windows can stay hot on actual consecutive primes

The [first four complete Euler windows](littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) all cooled in the [integer replay](littlewood-gilbreath-near-euler-actual-integer-heat.md). That is not true in general, even for actual consecutive primes and with no missing label. A segmented sieve of odd primes through 600,000,000 finds 32 full windows and 429 one-defect windows. Two full windows and 13 one-defect windows never reach a binary half-gap row. The first full hot window starts at **441,104,249** and has **apex 12 in half-gap units** (24 in original units). The second starts at **517,732,129** and has apex 2. Here the half-gap row is depth zero.

| Consecutive 40-prime window | Last three half-gap difference rows |
|---|---|
| 441,104,249 through 441,105,047 | [0,0,12] → [0,12] → [12] |
| 517,732,129 through 517,732,949 | [2,0,0] → [2,0] → [2] |

The preceding full window starts at 441,104,233 and cools at depth 36. Thus adjoining windows offset by one prime both have all 32 labels, yet one cools and the other has apex 12. A local apex above one is not a counterexample to Gilbreath: neither window starts at prime 2. This rules out just the proposed implication from full coverage to integer cooling, with no inference about the integer wall at the prime-2 boundary.

## Small certificate by trial division

This code checks each integer interval for every odd prime by trial division, reconstructs the proposed parity-tour labels, and computes the entire integer difference array. No wide-range sieve or downloaded prime lists are required for the witnesses.

```js
const W=[[441104249,441105047,[20,12,4,29,30,11,13,14,26,22,18,15,16,17,27,28,21,7,8,24,9,19,5,23,25,2,31,0,1,10,6,3],[[1,0,3,0,1,0,15],[1,3,3,1,1,15],[2,0,2,0,14],[2,2,2,14],[0,0,12],[0,12],[12]]],[517732129,517732949,[28,21,7,9,19,5,23,24,8,25,2,30,11,13,14,26,22,18,15,16,17,27,29,31,0,1,10,6,3,20,12,4],[[5,1,1,1,3,1,1],[4,0,0,2,2,0],[4,0,2,0,2],[4,2,2,2],[2,0,0],[2,0],[2]]]];
for(const [a,b,expected,tail] of W){
  const P=[];
  for(let p=a;p<=b;p+=2){
    let ok=true;
    for(let d=3;d*d<=p;d+=2)if(!(p%d)){ok=false;break}
    if(ok)P.push(p);
  }
  if(P.length!==40||P[0]!==a||P[39]!==b)throw Error("prime count");
  const labels=[];
  for(let i=0;i<32;i++){
    const x=Array.from({length:9},(_,j)=>(P[i+j]>>1)&1);
    let v=x[0]^x[8];
    for(let r=1;r<=4;r++){
      const m=8-r;
      for(let j=m;;j=(j-1)&m){v^=x[(r+j)%8]<<r;if(!j)break;}
    }
    labels.push(v);
  }
  if(new Set(labels).size!==32||String(labels)!==String(expected))throw Error("coverage");
  let d=P.slice(1).map((p,i)=>(p-P[i])/2), rows=[];
  while(d.length){
    if(d.every(x=>x<=1))throw Error("cooled");
    if(d.length<=7)rows.push(d);
    d=d.slice(1).map((x,i)=>Math.abs(x-d[i]));
  }
  if(JSON.stringify(rows)!==JSON.stringify(tail))throw Error("integer rows");
}
```

## Wide sieve replay

Use the [original census loop](littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) through 600,000,000 with segmented odd-prime marking instead of a full-size array. A rolling word u keeps the last eight prime-residue bits (oldest in bit zero). Precompute the 16 coarse labels V[u] by the preceding submask formula. On seeing a new prime of bit b, append label V[u] | ((u&1)^b), then shift u right and insert b at bit seven. Keep a ring of 32 labels, their frequency table, and the last 40 primes. At each full ring, reduce the half-gap row whenever 31 or 32 labels occur. The stream processed 31,324,702 odd primes. An independent count by direct trial division already suffices to disprove the full-coverage implication.
