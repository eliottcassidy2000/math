# Six adaptive named reads are necessary and sufficient for the one-lie mod-192 guard

In the [545-placement raw chart](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md), the only forbidden recipient gap endpoints are −135 and +104. A probe names an offset x and receives its raw prime label (a synthetic alternative need not be prime). Allow one arbitrary lie, including a response not equal to either of the two possible labels. Repeating a physical site is allowed; the budget counts reads. We need only decide whether the guard survives, not identify the exact recipient endpoint.

## Ordered reduction

Moving the sole spare unit from the reference gap ending at +1 to endpoint j shifts exactly the labels between the donor and recipient. For x≤0 the shifted label occurs iff j≤x. For x≥1 the shifted label occurs iff j>x. On a fixed x, therefore, the two honest raw labels are equivalent to the single cut j≤x; an off-alphabet reply can be mapped to either bit, which does not spend more than the already allowed lie. This reduction retains the marked cut, not just its number of candidates.

Restrict the lower bound to five recipient endpoints (−136,−135,−134,104,105) in order. Their reject/accept pattern is good/bad/good/bad/good. Every named read is now constant or one of four cuts, represented by prefix masks 1,3,7,15. For the upper bound use physical offsets −136,−135,+103,+104. They partition all 545 endpoints into five nonempty ordered bands with exactly the same cut behavior and acceptance pattern: each bad band is a singleton. In this sense the two neighboring cuts are the two retained marks of a K4 comparison: use both to decide singleton membership; the marginal cut alone cannot do it.

## Exact bounded-lie certificate

Store a pair (A,B) of masks for candidates consistent with zero or exactly one lie. On a reply certifying membership in mask R, update to (A∩R, (B∩R)∪(A\R)). The state can stop exactly when A∪B has just one verdict. An always-constant read cannot improve the worst-case budget, because its honest branch returns the same state. Thus exhaustion of these four cuts proves the query budget, not just a candidate strategy for it.

Here are the minimum additional depths on the two branches of each first read:
```
cut     membership reply    nonmembership reply
1                3                     5
3                4                     5
7                5                     4
15               5                     3
```
In particular every first read has a five-read tail and each attains six total. A fixed nonadaptive scheme needs exactly twelve: across each of the four adjacent good/bad joins, that cut alone separates the two candidates and must appear at least three times to correct one lie; repeat all four cuts three times and take their separate majorities.

```js
const all=31,bad=10,good=21,cuts=[1,3,7,15],memo=new Map();
function can(a,b,k){
  if(!((a|b)&bad)||!((a|b)&good))return true;
  if(!k)return false;
  const key=[a,b,k].join();
  if(!memo.has(key))memo.set(key,cuts.some(m=>[m,m^all].every(r=>
    can(a&r,(b&r)|(a&(r^all)),k-1))));
  return memo.get(key);
}
const row=cuts.map(m=>[m,m^all].map(r=>
  Array.from({length:7},(_,k)=>k).find(k=>can(r,r^all,k))));
if(JSON.stringify(row)!=='[[3,5],[4,5],[5,4],[5,3]]'||
   can(all,0,5)||!can(all,0,6))throw Error('guard budget');
```

This is guard membership with fresh named-label reads, not a proof of the 288-gap result in every modulus or a bound on the infinite prime wall.
