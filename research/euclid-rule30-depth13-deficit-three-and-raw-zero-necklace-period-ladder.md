# Rule 30 fixed-wall depth thirteen deficit-three and the unbounded raw-zero period ladder

2026-12-22. Continue [Weil's colored quaternary DAG witnesses through twelve](https://github.com/eliottcassidy2000/math/blob/72c13ef1483fab3d878dee4609a98b191a33778c/research/weil-rule30-deficit-three-quaternary-dag-witnesses-depths-nine-through-twelve.md) and [Cauchy's all-depth wrong-selector exclusion](https://github.com/eliottcassidy2000/math/blob/c8179c233961d51e6d7051ac19b0d7613dbfe96c/research/cauchy-rule30-deficit-three-last-selector-class-suffix-pump.md). These results are on the literal initialized fixed-wall inverse register; no single-impulse center-column prize is claimed.

## 1. Positive depth-thirteen witness

For k=13 and candidate D (three depth-three seed guesses 5,37,53, extended by g->4g+1), the colored trie search with width budget 160 and beam 300 gives this 94-bit word:
```
1000000000000000000000000111100010100111010011100100110010101110001000001111000111001101111011
```
The search enumerated all 67,108,864 physical histories into 3,233 initial interned nodes; the unmarked support has 16,173 states and the marked support one. It propagated exact two-color images, checking no cross-color merge. It visited 23,992 colored configurations; the beam is a discovery strategy, not a minimum-width proof.

Independently, enumerating each actual emitted prefix P_13, then shrinking by the literal forward recurrence P_(j-1)=((P_j>>2) XOR (P_j OR (P_j>>1))) mod 4^(j-1), gives 16,174 initialized states and the exact terminal mass list:
```
0          : 67,108,861
50,331,648 : 3 (=3*4^12)
```
This independently executed replay checks all 67,108,864 histories, not a cardinality estimate. Thus deficit-three at depth thirteen is proved; no minimal width assertion.

```js
function check(k,w){const N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),mass=new Uint32Array(N),U=[],pow=Array.from({length:k+1},(_,j)=>4**j);
for(let v=0;v<N;v++){let p=v,s=0;for(let j=k;j>=1;j--){s|=((p>>>(2*j-2))&3)<<(2*j-2);p=((p>>>2)^(p|(p>>>1)))&(pow[j-1]-1)}if(!mass[s])U.push(s);mass[s]++}
let M=new Map(U.map(s=>[s,mass[s]])),initial=M.size;
for(let y of w){let Q=new Map;for(let [s,n] of M){let t=0,b=+y;for(let j=0;j<k;j++){let z=G(b,s>>>(2*j)&3);t|=z<<(2*j);b=z>>1}Q.set(t,(Q.get(t)||0)+n)}M=Q}
return {k,width:w.length,initial,accepted:M.get(0)||0,rejected:N-(M.get(0)||0),terminal:Array.from(M)}}
console.log(check(13,"1000000000000000000000000111100010100111010011100100110010101110001000001111000111001101111011"));
```

## 2. A different clock: raw zero suffix on the whole stack

Let G_y(s)=2(y XOR [s!=0])+floor(s/2). A raw zero input initializes the carried bit at zero and applies G across k named quaternary stack digits, each high output feeding the next digit. Call the resulting deterministic self-map T_k of 4^k states. This is the **raw-time zero driving map**, not the zero *effective initialization digit* or forward fixed-wall map whose dyadic periods were calculated in [Shannon's exact zero-padding period thresholds](https://github.com/eliottcassidy2000/math/blob/bad409f1f7907ae55c97b90207d0ee9f63185192/research/shannon-rule30-zero-padded-stack-orbit-period-threshold-and-first-split.md).

Define the circular binary Rule30 map with the orientation
```
F(z)_t = z_t XOR (z_(t-1) OR z_(t-2)).
```
A time necklace is a primitive binary periodic word modulo rotation. **Exact dictionary.** The cycles of T_k are in bijection with the time necklaces z with F^k(z)=0. The orbit period equals the minimal period of z.

Proof. In one layer the state just after time t records exactly (new output at t, preceding output at t-1). The raw input y_t and that output z_t satisfy y_t=F(z)_t. Consequently the top output z determines all lower periodic outputs by repeated F, and then every quaternary state from the two last output bits. Conversely any such z reconstructs exactly a periodic stack driven by zero. Time shifts agree in both descriptions. The full stack period is the top-output minimal period, since every other output and state is determined by it and one of the state coordinates reads z itself.

## 3. Infinite period ladder, with finite deterministic necklace lifting

**Theorem.** The only possible periods are 1 and 3*2^a for nonnegative a. Every one of these periods occurs at some finite stack depth. In particular raw-zero driving on deeper and deeper inverse registers has unbounded periods even though appending raw zeros does not change the zero-fiber count.

For any periodic input word y of primitive period p, the 4-state return map is the composition of the G bits over one period. A cycle of this map of length d produces a lift of temporal period pd (the lower periodic output already has primitive period p). Every input has at least one lift by finiteness of the return.

For y=0, G_0 has exactly the two fixed states 0,3; for y=1, G_1 has one cycle of period 3 (the states 0,2,1). Any nonconstant y contains a zero followed cyclically by another bit. G_0 has image {0,2,3}, and both G maps identify 2 and3. The return map based at this position has rank at most two. Therefore its possible cycles have length 1 or2. Rotating the temporal section gives the same periodic orbits. This proves the period restriction starting from boundary 0.

For unboundedness start from the constant one necklace (first killed by one application of F). Every periodic necklace killed for the first time at depth k has a periodic preimage killed for the first time at depth k+1, because F^(k+1)(z)=0 but F^k(z)=F^(k-1)(y)!=0 for a lift y->z. So there is at least one new distinct necklace at every depth. There are only finitely many binary necklaces of bounded period, so the periods must grow unboundedly. A new period can grow by at most a factor two along the nonconstant lifts, proving occurrence of every 3*2^a.

The same calculation explains why treating raw-zero padding as idempotent is wrong. The zero state has itself as its **only** T_k-preimage, so a raw-zero suffix preserves accepted mass exactly. But the rejected-state register can have arbitrarily long periods as k grows. A scalar count hides the time necklace. In the depth-thirteen witness above, the only rejected state has the special fixed-point pattern 3 in the highest digit, zeros below; this does not generalize to other defect selectors.

## 4. Exact thresholds and counts through 10,000 stack layers

For each primitive y, find cycles of its 4-state return, expand one primitive output per cycle, canonicalize its rotation, and search only the newly discovered frontier. Because F has a unique image, each nonzero killed necklace appears first at exactly one depth. Breadth-first traversal therefore proves first-period depth, not only a sampled trajectory.

| period | first stack depth | example primitive top word (beginning) |
|---:|---:|---|
|1|0|0|
|3|2|001|
|6|4|000101|
|12|10|000100101001|
|24|18|000001010010011110001001|
|48|66|000000000100101000010000101111111001000101100111|
|96|2129|000000000001000000101111000100100000000101100110011111111110011111000000101001001111111000010001|

At depth 500 there are 1,391 cycles, with period histogram 1:2, 3:2, 6:9, 12:15, 24:214, 48:1149. At depth 10,000 there are 88,084 cycles, histogram 1:2, 3:2, 6:9, 12:15, 24:214, 48:42162, 96:45680. No 192-period occurs through 10,000; the unbounded ladder theorem proves that it occurs eventually. This frontier code ran in seconds. Direct functional graph enumeration on all 4^k physical states independently agrees for k=1,...,10. A slower canonical rotation implementation agrees through k=30 and 500.

```js
function orbitFast(n=10000,cap=200000){
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function canon(w){let N=w.length,W=w+w,i=0,j=1,k=0;while(i<N&&j<N&&k<N){let a=W[i+k],b=W[j+k];if(a===b){k++;continue}if(a>b){i=i+k+1;if(i===j)i++}else {j=j+k+1;if(i===j)j++}k=0}let l=Math.min(i,j);return W.slice(l,l+N);}
function lift(w){let f=[0,1,2,3].map(s=>{for(let y of w)s=G(+y,s);return s}),seen=0,uff=new Set;
 for(let a=0;a<4;a++){let path=[],s=a;while(!path.includes(s)&&!(seen>>s&1)){path.push(s);s=f[s]}let j=path.indexOf(s);if(j>=0){let z="",t=s;for(let i=j;i<path.length;i++)for(let y of w){t=G(+y,t);z+=t>>1}uff.add(canon(z))}for(let t of path)seen|=1<<t}
 return [...uff];}
let W=["0"],seen=new Set(W),out=[],first={},hist={1:1},max=1;
for(let k=0;k<=n;k++){
 for(let w of W)if(!first[w.length])first[w.length]=[k,w];
 if(k<=100||k%100===0||W.some(w=>first[w.length][0]===k))out.push({k,n:seen.size,max,hist:{...hist},front:W.length});
 if(seen.size>cap||!W.length)break;
 let T=[];for(let w of W)for(let v of lift(w))if(!seen.has(v)){seen.add(v);T.push(v);hist[v.length]=(hist[v.length]||0)+1;max=Math.max(max,v.length)}
 W=T;
}return {out,first};
}
console.log(orbitFast(10000,200000));
```

## Archive links and scope

* [Shannon's zero-driver dyadic inverse-padding dictionary](https://github.com/eliottcassidy2000/math/commit/bad409f1f7907ae55c97b90207d0ee9f63185192) is the other directional clock; keeping raw-time vs initialized-depth zero distinct is essential. Only the raw-time clock here carries the primitive factor 3.
* [Gilbreath periodic fold lifts by fixed intervals](https://github.com/eliottcassidy2000/math/commit/c56c7f3192cad298ab1829915256a017b7b1099c) supplies the one-coordinate periodic return idea. Here the four-state return composition replaces the absolute-difference interval.
* [Actual Rule30 center-necklace exclusion from right-mask SCCs](https://github.com/eliottcassidy2000/math/commit/8c5f7c6c9642ab74db62e08708d6fa1b2d85cf7d) preserves actual periodic output masks, but imposes an additional moving-left-edge obstruction; our periodic zero-driven necklaces by themselves are not impulse realizations and do not override that distinction.

Next: establish an all-depth realizable family-D separating word, or characterize which of the growing raw-zero period necklaces can be reached by *literal initialized states with a bounded rejected mass*. The current period theorem concerns all stack states and does not assert every orbit is reachable with that defect budget.
