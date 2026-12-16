# Aligned Gilbreath strips share one vertical register

[Two arbitrary strips](https://github.com/eliottcassidy2000/math/blob/41de85e5a25b718e56c6e6b8c97326b862eb84c2/research/littlewood-gilbreath-two-strip-rank-and-dyadic-xor-circuit.md) have an exact pairwise rank, but general triples can have a new XOR relation. Here is an exact **arbitrary-size** bank where the entire joint law reduces to an interval union: use a common left boundary, or a common right boundary in the top-row footprints. This retains the actual marked edge. The proof also gives the exact compatibility of prescribed strip words.

For any strip of width w starting at column a in parity row d, its readings are x^(a+i)(1+x)^d for 0≤i<w. Taking the jth internal difference at its left edge, for each 0≤j<w, is an invertible triangular change of its w readings. The new values have forms x^a(1+x)^(d+j). Hence, if the strips share a, they are just overlapping intervals [d,d+w−1] in **one vertical register**. Distinct register coordinates are independent linear forms, since they have distinct degrees. The entire bank has rank equal to the cardinality of the interval union. A set of assigned strip words is compatible exactly when its transformed values agree on the common coordinates; pairwise checks *are* sufficient in this aligned bank. For a shared right endpoint of the top-row footprints, reverse the top tape about that endpoint. Each x^i(1+x)^d is reflected to x^(R−i−d)(1+x)^d, interchanging the two cases.

If the color of a constant parity strip is not specified, its condition is that the transformed coordinates d+1 through d+w−1 all vanish. Under independent fair top bits, the joint probability is exactly 2^(-r), where r is the union length of these shorter intervals; there is no multiplicative approximation across rows. Whenever this union is contiguous, the whole test is equivalent on **every** integer tape to one longer constant-strip test at the shallowest depth. In such cases the two anchored orientations give identical counts when scanned over their full ranges, by reindexing the longer strip's start. A disconnected register can distinguish the two counts even if their fair probability agrees.

The linear proof extends to ordinary signed differences over a finite field, using 1−x and a possible scalar under reflection. For odd-prime *absolute* differences it does not bypass the sign-gauge problem or nonuniform input residues. The [vertical recurrence](https://github.com/eliottcassidy2000/math/blob/4850a712dd2608467f971532150c25d157daa8b5/research/heraclitus_gilbreath_periodic_fixed_column_exact_streak.md) explains why retaining a named column matters; the [Collatz prefix ballot improvement](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) likewise retains all tests on one orbit. The [prime-wheel monoid](https://github.com/eliottcassidy2000/abstract-structures/blob/8144e117fc3c2608961d14dc978f547fb43c911d/concepts/guarded-computation/prime-wheel-exact-boundary-monoid-and-streaming-states.md) gives the complementary direction: keep endpoint data until the required composition is specified.

## Exact counts on consecutive odd primes through two million

Listed depths are in the half-gap triangle. The width is 8 unless shown. Every start whose full footprint exists is counted.

| Bank | Register rank | Starts | Left anchor | Right anchor |
|---|---:|---:|---:|---:|
| 31,32,33,34 | 10 | 148890 | 184 | 184 |
| 31,34,38 | 14 | 148886 | 7 | 7 |
| 31,32,63 | 15 | 148861 | 4 | 7 |
| (31,8),(32,12),(36,6) | 12 | 148888 | 44 | 44 |

The third row's fair expected count is about 4.54 on each side. The difference 4 versus 7 is a finite count, not a uniform prime-run estimate. None of these rows establishes actual-prime mixing or a prime-gap bound.

```js
const NB=2000000,composite=new Uint8Array(NB+1),p=[];
for(let x=2;x*x<=NB;x++)if(!composite[x])for(let j=x*x;j<=NB;j+=x)composite[j]=1;
for(let x=3;x<=NB;x+=2)if(!composite[x])p.push(x);
let top=Uint8Array.from(p.slice(1),(q,i)=>((q-p[i])/2)&1),rows=[top];
for(let d=1;d<=72;d++){let prev=rows.at(-1);rows.push(Uint8Array.from(prev.subarray(1),(b,i)=>b^prev[i]));}
const cases=[[[31,8],[32,8],[33,8],[34,8]],[[31,8],[34,8],[38,8]],[[31,8],[32,8],[63,8]],[[31,8],[32,12],[36,6]]];
function scan(B,o){
 const off=B.map(([d,w])=>o?-(d+w-1):0);
 const lo=-Math.min(...off),hi=Math.min(...B.map(([d,w],j)=>rows[d].length-w-off[j]));
 function rk(B){let S=new Set;for(const [d,w] of B)for(let i=1;i<w;i++)S.add(d+i);return S.size;}
 function good(x){return B.every(([d,w],j)=>{const s=x+off[j],r=rows[d],t=r[s];for(let i=1;i<w;i++)if(r[s+i]!==t)return false;return true;});}
 let n=0;for(let a=lo;a<=hi;a++)n+=+good(a);
 return [rk(B),hi-lo+1,n];
}
const observed=cases.map(B=>[scan(B,0),scan(B,1)]);
if(JSON.stringify(observed)!=="[[[10,148890,184],[10,148890,184]],[[14,148886,7],[14,148886,7]],[[15,148861,4],[15,148861,7]],[[12,148888,44],[12,148888,44]]]")throw Error("prime replay");
```
