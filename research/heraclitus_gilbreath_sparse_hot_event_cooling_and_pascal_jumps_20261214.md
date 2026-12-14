# Sparse hot-event cooling: exact nonbinary drivers, Pascal jumps across cold runs

[Kaczynski's shallow checkpoint](https://github.com/eliottcassidy2000/math/blob/f792e8f189d433e947aa0d8c726a21d8faee0946/research/gilbreath_shallow_exact_checkpoint_and_true_parity_cooling_20261214.md) retains a shallow exact segment and lets later binary drivers cool the arrival. The segment can be replaced by the **sorted list of the nonbinary drivers only**, with no preset depth. Between two such events a binary arrival can jump directly to the next event by one Pascal read. The result is an exact even-edge update and a finite wall certificate; it neither assumes nor proves that future gaps always cool.

## Sparse invariant

Use half-height units on the even region, with odd wall left in original units. Index odd-prime half-gaps g_n from n=0 (first gap 3 to 5). Before appending g_n there are n old even drivers a_0,...,a_(n−1), followed by the old odd wall. Keep the locations and exact heights of just the drivers a_j>1. All other drivers are binary. For the next edge u_0=g_n and u_(j+1)=|u_j−a_j|.

1. Inside a run of binary old drivers with hot arrival u_j>1, subtract their parity bits, one at a time, recording the new hot cells. These are exact decrements because binary old heights equal their parity.
2. As soon as the arrival is binary, it stays binary up to the next old hot driver. Skip the remainder of the cold run. If there is another hot event at address r, recover its incoming exact height from u_r mod 2. Pascal gives
```
u_r mod 2 = XOR over k submask of r of (g_(n−k) mod 2).
```
This identity holds regardless of the earlier integer folds. It follows by reducing each difference modulo 2, then using Lucas on the binomial coefficients.
3. At an old hot driver perform the single exact absolute comparison. Record the new hot output if there is one, and repeat. After the last old hot event, stop at a cooled arrival rather than read any more cells. If the arrival remains hot after all n even drivers, the certificate fails rather than assuming it cooled.

The even right edge never uses the odd wall. If the previous wall is 1, a binary terminal arrival is 0 or 2 in original units, so the new wall is 1. Start with the exact prefix (2,3). This certifies a run without reading any of its odd wall cells.

Let h_old and h_new count the hot drivers in the two edges. There is exactly one general absolute fold per old hot driver. A binary subtraction either emits a new hot cell or is the last cooling step of its cold interval. There are at most h_old+1 such intervals. Thus the algorithm uses at most h_new+h_old+1 binary subtraction queries and at most h_old additional cold-jump parity queries. A query at address j can use 2^popcount(j) raw parity taps; that cost is separate. A single event can reheat a cooled arrival, which is why it is *not* safe to discard old hot events once an earlier stretch cools.

## Independent finite verification

Over **1,270,605** consecutive appends from (2,3) to prime **19,999,999**, every even tail cooled, and every retained hot cell matched an independently updated direct 256-layer strip. The sparse replay used:

- **12,539,776** general absolute folds, one per old hot driver.
- **4,690,795** binary subtraction queries (26,903,008 raw bit taps) and **1,848,325** cold-jump queries (11,148,217 raw bit taps).
- At most **159** simultaneous hot events. The latest depth of a hot cell was 160 (first uniform binary checkpoint 161); that record occurs at prime 17,051,981.

A dense adaptive variant folding to the previous last-hot cutoff used 23,125,207 general absolute folds on the same run. A uniform 161-layer magnitude replay uses 204,554,364 folds after truncating at the currently available depth. These are operation counts, not wall-clock comparisons or lower bounds for other algorithms. The published 8-million fixture is a useful checkpoint: through 7,999,993 from (2,3), the sparse method uses 5,050,921 absolute folds and reaches uniform checkpoint 134, agreeing with the shallow replay's later-start record. This is an improved observation strategy, not a record finite verification of the conjecture.

## Standalone replay

```js
const bound=20_000_000,s=new Uint8Array(bound+1),p=[];
for(let j=2;j<=bound;j++)if(!s[j]){
  p.push(j);
  if(j*j<=bound)for(let q=j*j;q<=bound;q+=j)s[q]=1;
}
const g=new Uint16Array(p.length-2);
for(let n=0;n<g.length;n++)g[n]=(p[n+2]-p[n+1])/2;

let hot=[],next=[],exact=0,sub=0,jump=0,subTaps=0,jumpTaps=0;
let maxDepth=0,maxHot=0;
let direct=new Int32Array(257),fresh=direct.slice();
for(let n=0;n<g.length;n++){
  next.length=0;let x=g[n],j=0;
  if(x>1)next.push(0,x);
  exact+=hot.length/2;
  for(let l=0;l<=hot.length;l+=2){
    const r=l<hot.length?hot[l]:n;
    while(j<r&&x>1){
      let b=0;
      for(let k=j;;k=(k-1)&j){
        b^=g[n-1-k]&1;subTaps++;
        if(!k)break;
      }
      sub++;x-=b;j++;
      if(x>1)next.push(j,x);
    }
    if(l===hot.length)break;
    if(j<r){
      let b=g[n]&1;
      for(let k=r;k;k=(k-1)&r){b^=g[n-k]&1;jumpTaps++;}
      jump++;x=b;j=r;
    }
    x=Math.abs(x-hot[l+1]);j++;
    if(x>1)next.push(j,x);
  }
  if(x>1)throw Error(["not certified",n,p[n+2]]);
  if(next.length){
    maxDepth=Math.max(maxDepth,next.at(-2)+1);
    maxHot=Math.max(maxHot,next.length/2);
  }
  // Independent direct finite strip check, not used by the verifier above.
  fresh[0]=g[n];
  for(let i=0;i<Math.min(n,256);i++)fresh[i+1]=Math.abs(fresh[i]-direct[i]);
  let seen=0;
  for(let i=0;i<=Math.min(n,256);i++)if(fresh[i]>1){
    if(next[seen++]!==i||next[seen++]!==fresh[i])throw Error(["hot mismatch",n,i]);
  }
  if(seen!==next.length)throw Error(["direct depth",n]);
  [direct,fresh]=[fresh,direct];[hot,next]=[next,hot];
}
const v=[g.length,p.at(-1),exact,sub,jump,subTaps,jumpTaps,maxDepth,maxHot];
if(v.join()!=="1270605,19999999,12539776,4690795,1848325,26903008,11148217,161,159")
  throw Error(["summary",v]);
```

The relevant open bound is now phrased on the sparse state: after the final hot event, the number of paid binary subtractions before the old wall must cover the remaining excess. Neither small hot-event counts in this scan nor the individual event updates supply that all-depth bound.
