# The bare strict cap falls to a mod-three hot-cone test

[Ramanujan's strictness cap](https://github.com/eliottcassidy2000/math/blob/76ff6e22fcdb2b350202acf4d210b32252afe660/research/ramanujan-gilbreath-bounded-gap-quadratic-excess-sign-packing.md) is 2P in full gaps at width P. For a consecutive odd-prime block with P≥4, it is unattainable whenever **P≡1 mod 3**. It is also unattainable at dyadic P=8,32,128,512,2048,8192,32768,131072 by finite hot-cone certificates (below). These obstructions need no chosen sign budget or frozen stencil. The resulting necessary gap is at least 2P+2, not claimed sharp for the primes.

Use half-gap units. Under exact equality every row has maximum equal to its width, since it starts at most P, ends with a positive integer, and decreases by at least one at each step. Therefore a source entry P and an adjacent entry 1 must occur: the first row realizes P−1. If P≡1 mod 3, these two gaps, both in half or both in full units, have the same nonzero residue. Their three successive endpoints cover all classes mod 3. The only possible prime exception is a block starting at 3, but then 3,5,7 give a tie at the first difference. The same exception check applies below.

For a smaller finite certificate, take any maximum P−w+1 at height w−1. Its causal cone has source length w. From its apex down, at length m each row must have maximum H=P−w+m. When a child row has an entry H−1, at any selected occurrence the preimage must put 1,H or H,1 at its parents. Invert the remaining absolute differences outward from those parents, keeping only values in [1,H]. Unlike scanning all P gaps, the resulting enumeration only uses the cone width. The top partial sums must omit one residue mod 3 because the top tape is a contiguous subwindow. The enumeration proves no such cone for the table below.

| P | w | valid integer preimage cones | mod-3 survivors |
|---:|---:|---:|---:|
|8|8|72|0|
|32|10|208|0|
|128|10|268|0|
|512|15|2544|0|
|2048|17|8248|0|
|8192|18|16560|0|
|32768|21|135232|0|
|131072|22|265600|0|

The source-scale choice of a maximum remains physical, in the same sense as the [cold-cone handoff](https://github.com/eliottcassidy2000/math/blob/70bfdcac6eff440096524c647d9875a3b2d08307/research/gilbreath-dyadic-handoff-physical-dual-endpoint-bank.md): the endpoints outside the cone cannot rescue a failed arithmetic test inside it. By contrast the [frozen octic onset](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) has no such strict cap premise. The odd dyadic exponents beyond this replay are not settled here.

```js
const cone=(n,w)=>{
let ys=[[n-w+1]];
for(let m=2;m<=w;m++){const H=n-w+m,next=[];
for(const y of ys){const at=y.indexOf(H-1),a=[];if(at<0)throw Error("max");
const right=(j)=>{if(j===m-1){next.push(a.slice());return;}for(const x of [a[j]+y[j],a[j]-y[j]])if(x>=1&&x<=H){a[j+1]=x;right(j+1);}};
const left=(j)=>{if(j===0){right(at+1);return;}for(const x of [a[j]+y[j-1],a[j]-y[j-1]])if(x>=1&&x<=H){a[j-1]=x;left(j-1);}};
for(const [u,v] of [[1,H],[H,1]]){a[at]=u;a[at+1]=v;left(at);}
}ys=next;}
let good=0;for(const a of ys){let r=0,seen=1;for(const x of a){r=(r+x)%3;seen|=1<<r;}if(seen!==7)good++;}
return [ys.length,good];
};
for(const [P,w] of [[8,8],[32,10],[128,10],[512,15],[2048,17],[8192,18],[32768,21],[131072,22]])
 console.log(P,w,cone(P,w));
```
