# An anchored carry mask cannot lose normalized weight at larger scales

Combine the [even-line carry tensor](https://github.com/eliottcassidy2000/math/blob/2089bd14c9ea50c06d64ccdf9ce8d743df15fed6/research/ramanujan_gilbreath_mod_four_pascal_carry_tensor.md), the [small-shell anchor test](https://github.com/eliottcassidy2000/math/blob/89915b51ceaed336e42e06438826ae3651cf4b90/research/gilbreath_carry_tensor_second_third_shells_20261214.md), and the atlas's [curried prefix viewpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md).

Let b be the word of successive parity transitions of the normalized top gaps, of length 2^k. In the ternary carry mask, choosing either non-apex symbol at every coordinate gives exactly b at depth one. The even-line relations then give a direct description of *every* remaining entry: identify the two non-apex symbols with binary 0 and 1, and the apex symbol with a free coordinate. The tensor entry is the XOR of b over the corresponding binary face. Thus its support size W is literally the number of faces with odd intersection with b, including zero-dimensional and full faces. The marked apex is the full-face parity.

## Sharp extension from an anchored dyadic prefix

Appending 2^k transitions to a 2^k prefix extends the tensor by three slices U,V,U⊕V. The first two are the old-prefix and new-half tensors; the third is the face parities of their pointwise XOR. Therefore
```
W(new) = 2 W(old) + 2 |supp(V) minus supp(U)|.
```
More generally if the first 2^m transitions are prescribed and their tensor has w active marks, every continuation to depth 2^k has at least 2^(k−m) w. This is exact in the abstract model: append zero transitions, in which case every nonzero old address has a minimum-size nonzero tensor in the added coordinates. The same lower bound applies from any *aligned* prescribed block, by choosing the corresponding binary digits in the large cube. Neither oddness of the apex nor a probabilistic assumption is needed.

More precisely, partition the full tensor by its low-m ternary addresses. At an address where the old tensor equals one, the added high-dimension tensor weighs at least 2^(k−m). One gets equality only if every such fiber is a two-symbol box and every old-zero address has a zero fiber. This condition is on real compatible tensors, not on independent choices of those fibers. When the prescribed prefix apex is even and the final apex is odd, the fiber at the low apex address now also has weight ≥2^(k−m). Thus changing apex parity from even to odd adds at least one entire minimum fiber above the prefix bound.

## Actual prime prefix

| First transitions | Active marks | Lower bound factor per unit of future dyadic depth |
|---:|---:|---:|
| 16 | 44 | 2.75 |
| 1,024 | 29,380 | 28.6914… |
| 8,192 | 795,678 | 97.1287… |
| 32,768 | 7,174,172 | 218.9384… |
| 65,536 | 21,524,794 | 328.4423… |

In particular *every* corresponding later dyadic wall mask has at least 21,524,794·2^(k−16) active modulo-four comparison locations. This upgrades a finite shell exclusion to a permanent lower bound from a single actual prefix. These are places at which an independently supplied orientation could change the next bit. Neither the number of nontrivial changes in the actual integer comparisons nor a positive integer charge is bounded by this argument.

## Replay (JavaScript)

```js
console.log((() => {
const W=(a,i=0,n=a.length)=>{if(n===1)return a[i];const h=n/2,j=i+h;let w=W(a,i,h)+W(a,j,h);for(let k=0;k<h;k++)a[i+k]^=a[j+k];w+=W(a,i,h);for(let k=0;k<h;k++)a[i+k]^=a[j+k];return w;};
const N=1_000_000,a=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!a[i])for(let j=i*i;j<=N;j+=i)a[j]=1;
const p=[];for(let i=3;i<=N;i+=2)if(!a[i])p.push(i);
const g=p.slice(1).map((v,i)=>(v-p[i])/2%2), b=g.slice(1).map((v,i)=>v^g[i]);
return Array.from({length:17},(_,k)=>{const m=2**k,w=W(b.slice(0,m));return [k,w,w/m,b.slice(0,m).reduce((a,x)=>a^x,0)];});
})());
```
