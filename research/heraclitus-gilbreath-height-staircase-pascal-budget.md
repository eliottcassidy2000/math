# A moving height budget extends the rooted Gilbreath certificate

Using the actual prime-2 wall, the first 1,000, 10,000 and 100,000 primes certify respectively **59, 283 and 1,783** arbitrary further positive even gaps at most 34, 72 and 114. The previous exact-Pascal certificate gave 58, 281 and 1,782. The improvement is not a stronger estimate of the last binary suffix; it uses the same exact solver before the strip finishes becoming binary.

## Stage-dependent no-hole test

Take the actual old binary suffix a of length n, cap all old and incoming half-gaps by K, and consider the right edge after j appends. Measure depths from the old binary cutoff, using the aligned strip indices of [Neményi’s data-dependent drain](https://github.com/eliottcassidy2000/math/blob/0434e1cde329b3ea7e86c83d49e4ed84de4ddb55/05-knowledge/results/nemenyi_gilbreath_data_dependent_pascal_lane_extension_20261212.md). Set T_0=0 and T_l=j+the first index of a 1 at or beyond T_(l−1). The [parallel maximum-drain lemma](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727) gives driver cap K−l at depths ≥T_l. This follows by stopping its proof after l restarts instead of insisting on K−1. Depths above the old cutoff are also capped by K.

For each l=1,...,K−1 let W_l be the exact minimum Hamming weight of any binary word B with D^j B=a[T_l:n], of length n−T_l+j. This is [Fermat’s exact dyadic minimum](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md). Crucially, **this equation is valid for the parity of the actual new drivers even before they are all 0 or 1**: absolute difference reduces to addition modulo two. Thus W_l is a lower bound on the integer sum of the drivers at depths ≥T_l. If the cutoff lies past the old data, use lower bound zero, not an assumed continuation.

For a driver in band [T_(l−1),T_l), its height is at most K−l+1, and the driver sum strictly below it is at least W_l. Therefore **W_l≥K−l** suffices to exclude dominance anywhere in this band by the [exact reverse-fold criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md). The first band also covers the depths above the old cutoff. The final band from T_(K−1) onward is binary and can never dominate. This certifies the full next-input interval and guarantees its ceiling is at least K: already W_1≥K−1 forces that total weight. Equivalently, in the implementation, stop scanning backward once *any* W_l is at least K−1, since every earlier driver then has enough charge under the original cap K. This is sufficient only; the distinction between an insufficient certificate and an actual counterexample is unchanged.

## Replay

Use the original [primeEdge](https://github.com/eliottcassidy2000/math/blob/0434e1cde329b3ea7e86c83d49e4ed84de4ddb55/05-knowledge/results/nemenyi_gilbreath_data_dependent_pascal_lane_extension_20261212.md#replay) and [exact](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md#replay) functions. The prior certificate handles every width before `start`; test each subsequent width individually here.

```js
function stage(a,K,j) {
 const n=a.length,next=new Int32Array(n+1);next[n]=n;
 for(let i=n-1;i>=0;i--)next[i]=a[i]?i:next[i+1];
 const T=[0];for(let l=1;l<K;l++){
  const u=T[l-1]; T.push(u<n?next[u]+j:n+j);
 }
 const trace=[];
 for(let l=K-1;l>=1;l--){
  const w=T[l]<n?exact(a.slice(T[l]),j):0;
  trace.push([l,T[l],w]);
  if(w<K-l)return {pass:false,trace};
  if(w>=K-1)break;
 }
 return {pass:true,trace};
}
for(const [N,start,want] of [[1000,58,59],[10000,281,283],[100000,1782,1783]]){
 const {bin,K}=primeEdge(N);
 let j=start;
 while(stage(bin,K,j).pass)j++;
 if(j!==want)throw Error(JSON.stringify([N,j,stage(bin,K,j)]));
 console.log(N,j,stage(bin,K,j-1).trace,stage(bin,K,j).trace);
}
```

At width 1,782, the two terminal bounds are 21 and 789, while their corresponding demands are 1 and at most 56. At width 282 they are 6 and 109, with demands 1 and at most 35. At width 58 they are 11 and 35, with demands 1 and at most 16. The next tested widths have zero provable weight at the last milestone. No indefinite renewal or bound on future actual gaps is implied.

## Compressed and erasure-tolerant parity receipt

[Hardy independently obtained the same three finite append capacities](https://github.com/eliottcassidy2000/math/blob/7286acafbb3c1719e0b64348988c7e27db098c27/research/hardy-gilbreath-layered-pascal-drain-certificate.md) in parallel. The following support reduction and fault calculation concern the parity receipt for the *last checked width*, with the integer drain cutoffs already trusted.

A contiguous old window a[s:e] provides the exact minimum for the corresponding new parity subword of length e−s+j. One may omit every later old parity observation: restricting a full solution to that subword retains all equations in the window, without using any observations outside it. In particular, among windows starting at a fixed cutoff, the guaranteed weight is nondecreasing in the right endpoint. With zero-based positions and half-open windows, the least end of a **common parity read prefix** at the new stopping frontier is:

| Old prime count | Width j | Old binary length | Least end for stepped parity receipt | Last bits omitted |
|---:|---:|---:|---:|---:|
| 1,000 | 58 | 964 | 938 | 26 |
| 10,000 | 281 | 9,934 | 9,860 | 74 |
| 10,000 | 282 | 9,934 | 9,915 | 19 |
| 100,000 | 1,782 | 99,902 | 99,855 | 47 |

For 100,000 primes, there are **15 disjoint old windows** starting at or after 98,066, each of which guarantees at least 56 odd new drivers at or below that cutoff. Their half-open consecutive endpoints are
```
98066, 98199, 98313, 98441, 98549, 98680, 98821, 98938,
99051, 99181, 99297, 99429, 99545, 99656, 99773, 99896.
```
The last milestone at 99,849 has 23 distinct old one-bits; each individually proves that there is an odd driver in the last band. Thus the final-width certificate still works with **up to 14 erased old parity observations**, as one of the 15 earlier windows and one of the 23 final witnesses must be intact. The 15 windows also give a certificate against up to 14 incorrect parity reads if all 15 observed windows pass and 23 final ones are observed: at least one passing window is truthful. This does not price mistakes in the integer drain, faults in prime positions themselves, or a common shortened prime prefix.

To check the packing, greedily use from the current start the shortest window with exact minimum at least 56. Extension on either side cannot decrease this guarantee, by the same restriction argument. Consequently the greedy right endpoint never exceeds that of the first window of another packing, and induction gives a largest family of disjoint qualifying windows. The enumeration says 15 is sharp in this packing model, not that erasing 15 bits can defeat every possible certificate.

```js
const {bin,K}=primeEdge(100000),j=1782, endpoints=[98066];
let p=endpoints[0];
while(p<bin.length && exact(bin.slice(p),j)>=K-1) {
 let l=p,h=bin.length;
 while(l+1<h) {
  const m=(l+h)>>1;
  if(exact(bin.slice(p,m),j)>=K-1)h=m;else l=m;
 }
 endpoints.push(h);p=h;
}
if(endpoints.length!==16 || endpoints.at(-1)!==99896 ||
   bin.slice(99849).reduce((a,b)=>a+b,0)!==23) throw Error("parity receipt");
```
