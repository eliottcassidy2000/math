# The exact largest cap-four Gilbreath boundary fiber

Consider width k≥2 absolute-difference strips with all old heights in {0,1,2,3,4}. Two strips are identified when both edges of their full difference triangles agree, equivalently by the [arbitrary-drive observer theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md) when their known old outputs agree. The exact largest fiber is
```
(3^(k−2) + 2(k−2) + 3)/4.
```
The [constant-one family](https://github.com/eliottcassidy2000/abstract-structures/blob/f0b26a3be3cff32715f4a2d3a2f427de9ade96e1/abstract-concepts/gilbreath-two-boundary-exact-small-height-fibers.md) therefore is globally extremal, not just one large construction. The proof uses a 625-state end table and an exact check only for widths ≤7, not long-width extrapolation.

## Why any maximizer at width ≥8 lies in the odd-end even-interior regime

Modulo two, any one complete edge determines the original parity word by the unit-triangular Pascal map. The two endpoints are known exactly. Call the first four positions a good left block when the endpoint is odd and the next three positions are even; reflect for the right block. Reading the first four entries of an edge only depends on that end block. Enumerating its 5^4 states gives maximum 14 possibilities for any one-edge record and maximum 12 if its parity block is not good. Each record fixes its parity, so good and bad populations do not mix.

At width ≥8 the blocks are disjoint. Set n=k−2. If either block is bad, the full fiber size is at most 12·14·3^(n−6), strictly smaller than 3^n/4. If both are good but an odd site occurs in the middle, that site has two choices rather than three, so the upper bound is 14²·(2/3)·3^(n−6), again strictly less than 3^n/4. Thus the only remaining contenders have both endpoints odd and every interior height even.

## Conditional linearity does the rest

Write the interior as 2a with a in {0,1,2}^n. Fix the parity tape p of a, and let q mark its 2s. During an interior difference step the parity tape evolves by XOR of neighbors, and q evolves by XOR of neighbors gated to zero unless both are even. For fixed p this is linear in q through all layers. Each outer boundary height is odd (1 or 3) until the final apex. For a prescribed outer edge record, the successive values b,b′ reveal the inner boundary entry via b′=|b−2a|, which is injective on the given parity class of a. Thus at fixed p the number of interiors is at most the size of the kernel of that fixed linear map to the two inner q-boundaries (zero if inconsistent). This upper bound does not depend on the particular outer record or its initial odd endpoints.

Take endpoints 1 and let each nonfinal outer boundary value be 1 and the apex 0. For every p this asks precisely that both inner q-boundaries vanish, and is consistent (choose q=0). Thus it attains every fixed-p bound at once. For the inner ternary tape, the two boundaries stay in {0,1} iff its first and last nonzero entries are both 1, or it is all zero: a leading zero run moves a first nonzero entry left unchanged, while a word with first nonzero 1 retains that property or becomes zero. The count is 1+n+Σ_(1≤i<j≤n)3^(j−i−1)=(3^n+2n+3)/4. This proves global optimality for width ≥8; the smaller widths give 1,2,4,9,23,64 by the finite check.

## Replay

```js

function sig(a,both){
 let l=0,r=0;while(a.length){l=5*l+a[0];r=5*r+a.at(-1);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 return both?l+"/"+r:String(l);
}
function words(k,run){
 const a=Array(k).fill(0);
 function gen(i){if(i===k){run(a);return;}for(let j=0;j<5;j++){a[i]=j;gen(i+1);}}
 gen(0);
}
function increment(M,k){M.set(k,(M.get(k)??0)+1);}
const good=new Map(),bad=new Map();
words(4,a=>increment((a[0]&1)&&!a.slice(1).some(x=>x&1)?good:bad,sig(a,false)));
if(Math.max(...good.values())!==14||Math.max(...bad.values())!==12)throw Error("local bound");
const fs=[];
for(let k=2;k<=7;k++){
 const M=new Map;words(k,a=>increment(M,sig(a,true)));
 let v=0;for(const x of M.values())v=Math.max(v,x);fs.push(v);
}
if(String(fs)!=="1,2,4,9,23,64")throw Error(fs);

```

The [older full-guard calculation](https://github.com/eliottcassidy2000/math/blob/a8b3b3d6249b060aebc312915e49a942804c9083/research/ramanujan-gilbreath-width52-product-conditioned-apex-deadline.md) also conditions on a fixed named tape before counting residual ambiguity, but counts probes for a different state. This is an exact arbitrary-height-drive quotient on bounded synthetic input states. It does not assert real prime tapes have these fibers or settle the prime-2 wall.
