# With no trusted span, four OR reports beat five XOR reports

**FINITE-EXACT.** In [Hadamard's span-free two-error model](hadamard-gilbreath-spanfree-two-errors-eleven-fixed-six-adaptive.md), read all 43 third-row entries and allow two bad reports in total. There is no trusted span or separate span bit; the terminal prefix may be measured as an ordinary, fallible address. The goal is to recognize either reference tape, not tell them apart. The exact fixed aggregated budgets are **four binary OR reports**, optimal even among arbitrary fixed aggregate reports, and **five binary XOR reports**. Both constructions use Hadamard's eleven distinct physical addresses. They work already on the 17-wheel, and both lower bounds hold on the full wheel. With trusted span the [corresponding budgets are three and four](erdos-gilbreath-two-errors-or-beats-xor-pooling.md).

## Upper bounds

Addresses [family,index] use zero-based indices within the gap row (0), first difference row (1), second difference row (2) and anchored prefixes without the origin (3). At each address write 1 if the measurement differs from its reference value. Both targets give the same reference values at all eleven selected addresses. Use the following disjoint pools:

```
OR  [[[0,11],[0,18],[0,26],[0,45]],[[0,12],[1,18],[1,44]],[[1,10],[2,16],[2,43]],[[3,45]]]
XOR [[[0,11],[0,18],[0,26],[0,45]],[[0,12],[1,18]],[[1,10],[1,44]],[[2,16],[2,43]],[[3,45]]]
```

Every rival at third-row distance k≤4 needs at least 5−k extra mismatches from the targets. The replay verifies this for the 77-tape 17-wheel census; farther rivals already have distance five. Thus accept the reported word exactly when it differs from the common target word in at most two positions. Disjoint input pools preserve the one-input/one-report guarantee for independent physical sensors; this is not a model of corruption to an upstream tape from which all sensors are recomputed.

## Sharp lower bounds, including overlapping XOR pools

Start at the target containing offset 78. There are three full-wheel rivals obtained by editing offset 60 to 58, shortening the terminal span 292 to 288, or doing both. Their third-row mismatch supports are respectively {8,12}, {42}, and {8,12,42}. The shortening alone forces four distinct extra *reports* to differ, independent of their form, since it begins at distance one.

For XORs, allow arbitrary per-address Boolean encodings and even overlapping pools. The early and terminal edits touch disjoint sets of allowed physical addresses. Thus each fixed XOR sees the change of the combined edit as the XOR of the changes from its constituents. With just four reports the short alias must flip all four bits. The early edit must flip at least three. Their combined edit then flips at most one (the complement of the early change vector), but needs at least two. Five is therefore necessary. The mechanism is a forced complement rather than the complete XOR cancellation in the trusted-span model.

## Replay

Use [Hadamard's replay](hadamard-gilbreath-spanfree-two-errors-eleven-fixed-six-adaptive.md#reproduce-from-the-linked-replay) with bound=17, retaining O,T,R,src,gaps. Each tape entry of R has its mismatch count k and raw prefix tape p.

```js
const L=[[[0,11],[0,18],[0,26],[0,45]],[[0,12],[1,18],[1,44]],[[1,10],[2,16],[2,43]],[[3,45]]], X=[[[0,11],[0,18],[0,26],[0,45]],[[0,12],[1,18]],[[1,10],[1,44]],[[2,16],[2,43]],[[3,45]]];
const key=([d,i])=>src[d](gaps(O))[i];
if(R.length!==77)throw Error("wheel");
for(const [e,k,p] of R){
  if(!k)continue;
  for(const [groups,parity] of [[L,false],[X,true]]){
    const d=groups.reduce((s,G)=>{
      const b=G.map(v=>Number(src[v[0]](gaps(p))[v[1]]!==key(v)));
      return s+(parity?b.reduce((a,x)=>a^x,0):Number(b.some(Boolean)));
    },0);
    if(k+d<5)throw Error("pooled distance");
  }
}
for(const [i,j] of [[1,0],[0,1],[1,1]]){
  const q=O.map((x,k)=>k===12&&i?58:k===46&&j?288:x);
  const a=R.find(r=>String(r[2])===String(q));
  if(!a||a[1]!==2*i+j||[3,5,7,11,13,17,19,23,29,31,37,41,43,47]
     .some(p=>new Set(q.map(x=>x%p)).size===p))throw Error("lower witness");
}
```

This is a finite recognition theorem, not a prime-adjacency or a Gilbreath proof.
