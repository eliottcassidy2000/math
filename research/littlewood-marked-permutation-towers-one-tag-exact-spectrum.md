# Exact one-tag height spectrum for marked permutation towers

The [minimum-leaf rigidity theorem](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) allows a second tag to pad a height-h tower to any L≥2^h. Without a second tag there are two genuine holes. For any h≥3, the exact attainable leaf counts at height h are

    2^h and every L≥2^h+3, but not 2^h+1 or 2^h+2.

At height two the only hole above the minimum is five: six works by a ternary first merge. At height one every L≥2 works, and height zero works at every L≥1. This is for the canonical full automorphism tower of the specified finite tagged actions, not a classification of arbitrary finite group towers.

## The whole near-minimum band

For 2^h≤L<3·2^(h−1), a height-h tower has exactly the following form:

* the binary backbone consisting of two singleton types and one copy of each all-binary arity list of lengths 1,…,h−1;
* any multiset of other initial types of total leaf weight L−2^h, each containing at least one arity greater than two.

To prove necessity, follow a copy backward from the last merger as in the rigidity theorem. There is a merger at each depth along its ancestral path. If the earliest merger combines at least three factors, or combines factors with two or more sites, the final weight is at least 3·2^(h−1) (or at least 2^(h+1) in the latter case). Hence the first merger is the two singleton leaves, and every later merger is binary by [the unique-suffix classification](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). The unique-suffix argument makes every other copy on the path a parked initial one, and one that has not merged earlier. Therefore the singleton multiplicity is exactly two and the binary types on the backbone each occur exactly once initially. Any longer all-binary list would have weight at least 2^h, exceeding the excess budget. This proves necessity. Conversely, an arity greater than two cannot be erased by prefixing arities. Thus the padding has no way to collide with the binary backbone, which advances by only binary merges. The padding has fewer than 2^(h−1) leaves, so its own tower stops strictly sooner.

## Exact realizations

For h≥3, excesses one and two are in that rigid band, and no type containing an arity greater than two weighs less than three. For every excess e≥3, append just the one-entry type (e) to the backbone, which never interacts with it and is already complete. For h=2, the same exclusion gives the hole at L=5, but L=6 is realized by three singleton types and a parked type (3). For h=1, one parallel merge of all L singleton types suffices. Thus for a fixed L the maximum height is floor(log₂ L), except at the named holes just above a power of two, where it is one smaller.

## Replay

Enumerate every initial arity-list multiset through 18 leaf sites and evolve by the exact parallel merger rule.

```js
function types(n){
 const a=n===1?[[]]:[];
 for(let d=2;d<=n;d++)if(n%d===0)for(const s of types(n/d))a.push([d,...s]);
 return a;
}
function height(xs){
 let h=0;
 while(1){
   const c=new Map();for(const x of xs)c.set(x,(c.get(x)||0)+1);
   if([...c.values()].every(m=>m===1))return h;
   xs=[...c].map(([s,m])=>m===1?s:m+(s?","+s:""));h++;
 }
}
let checks=0;
for(let L=1;L<=18;L++){
 const ts=[];for(let n=1;n<=L;n++)for(const a of types(n))ts.push([n,a.join(",")]);
 const seen=new Set();
 function visit(r,j,xs){
   if(!r){checks++;seen.add(height(xs));return;}
   for(let k=j;k<ts.length&&ts[k][0]<=r;k++)visit(r-ts[k][0],k,[...xs,ts[k][1]]);
 }
 visit(L,0,[]);
 const pred=new Set([0]);if(L>=2)pred.add(1);
 for(let h=2;2**h<=L;h++){
  const e=L-2**h;
  if(e===0||e>=3||(h===2&&e===2))pred.add(h);
 }
 if([...seen].sort().join()!=[...pred].sort().join())throw Error([L,[...seen],[...pred]]);
}
console.log(checks);
```
