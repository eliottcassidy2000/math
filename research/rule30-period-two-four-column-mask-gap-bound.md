# A fourth right column changes the period-two mask obstruction

[Paley's sparse-mask control](https://github.com/eliottcassidy2000/math/blob/403f521c8d24b5f718fd88714f458a49aa63cc6c/research/rule30-masked-neighbor-logarithmic-obstruction-and-period-two-strip.md) satisfies a shorter strip. Impose the Rule 30 updates at four right sites (sites 1–4), with a nominal alternating center and completely free site 5 at every tick. At the center-zero times put a_n=u_(2n)(1). **After its first one, a has no adjacent ones and no five consecutive zeros.** In fact every concatenation of a one followed by 1,2,3 or 4 zeros is realizable in this four-site strip. The lower density of retained ones among all ticks, conditioned on the actual impulse center eventually alternating, is therefore at least **1/10** (upper density at most 1/4). The actual impulse supplies a mark via the [expanding-left-edge obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md): an eventually zero mask and an alternating center would give identical prefixes of arbitrary length on two shifted start rows, impossible. No existence or nonexistence of an eventual alternating center is inferred.

## Exact 16-state transfer

Encode the four right-even bits as s, with site 1 least significant. For a center bit c and current fifth bit e, the right-strip update is
```
F(s,c,e) = (((s<<1)|c) XOR (s | ((s>>1)|(e<<3)))) & 15.
```
At the zero phase take the four successors F(F(s,0,e),1,d), with e,d independently chosen. A sample a admits only states whose least significant bit equals a. Enter a one starting from all 16 states. The successor set U after that sample is {0,2,4,8,10,12,14}. On taking g zero samples its possible successor sets for g=0,1,2,3,4,5 are:
```
0: 0 2 4 8 10 12 14
1: 0 1 2 4 7 8 9 10 12 13
2: 0 1 2 7 8 9 10 13
3: 0 1 7 8 9 13
4: 1 7 9 13
5: empty
```
From g=1,…,4 one more sample 1 returns exactly U. From g=0 it is impossible. Thus every legal sequence of gaps is extendible to every finite length and hence to an infinite strip, by compactness of the finite branching tree. The free outer column is crucial: this is a necessary constraint on the actual orbit under a period-two hypothesis, and a sufficiency result only for this strip.

```js
const F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<3))))&15;
const G=Array.from({length:16},(_,s)=>[0,1,2,3].map(k=>F(F(s,0,k&1),1,k>>1)));
const step=(V,a)=>[...new Set(V.filter(s=>(s&1)===a).flatMap(s=>G[s]))].sort((x,y)=>x-y);
const U=step(Array.from({length:16},(_,i)=>i),1);
let V=U,counts=[];
for(let k=0;k<6;k++){counts.push(V.length);const W=step(V,1);if(k>=1&&k<=4?W.join()!==U.join():W.length)throw [k,W];V=step(V,0);}
if(counts.join()!=="7,10,8,6,4,0")throw counts;
```
