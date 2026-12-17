# Sharp delay for a fresh inverse arm with one switch

In the positive shortcut Collatz map, start at n>0 and follow r consecutive odd steps. The r-th landing is y=(3/2)^r(n+1)−1. Seek a fresh smaller source by taking a≥1 reverse doublings followed by h≥1 reverse odd steps, with no interleaving. This is a particular family of inverse words, not the unrestricted inverse tree. The first reverse edge is fresh since the original final forward edge was odd. The earlier [positive-reference obstruction](https://github.com/eliottcassidy2000/math/blob/15222cdf0a0d74f9ca697be4fd517768fb5c9539/research/collatz-early-join-exact-coverage-and-positive-reference-obstruction.md) allows arbitrary words but only gives a necessary reserve in the odd count; here the forced initial even segment itself can be exponentially long.

**Exact gate.** Set v=v₃(n), H=r+v, and C=1+2^a((3/2)^r−1). Every successful one-switch arm must satisfy
```
v₃(C)=H,  h>H.
```
The least eligible a is the smallest positive exponent for which
```
2^a(2^r−3^r) ≡ 2^r mod 3^H, but not mod 3^(H+1).
```
This is an exact discrete logarithm gate: 2 generates both unit groups, so the lower congruence gives one class modulo 2·3^(H−1) and one of its three refinements is removed. For r=1, LTE gives v₃(C)=1+v₃(a−1) for even a, while odd a cannot pass. Hence the minimum initial run is **3^v+1**, sharp on an infinite cylinder for each v.

Indeed the end of the inverse arm is m=(2/3)^h(2^a y+1)−1, since the odd inverse multiplies z+1 by 2/3. Its integrality is precisely 3^h|(2^a y+1). Each intermediate inverse is then positive integral. The ratio (2^a y+1)/(n+1) lies between C and 2^a(3/2)^r, and is strictly greater than C because a≥1 and n>0. If h≤v₃(C), then (3/2)^h≤3^h≤C, so m cannot be smaller. Thus h>v₃(C); to allow cancellation beyond v₃(C) in 2^a y+1=C+2^a(3/2)^r n, the two summands must have the same valuation. This proves the gate.

**Sharpness including the odd part.** For the least eligible a define h₀ as the least h with (3/2)^h>2^a(3/2)^r. For sufficiently large n the real size test at that a requires exactly h≥h₀: equality at the limit is impossible by unique factorization and a≥1. For all a'>a the size threshold is nondecreasing in a', so no such word can cost less than a+h₀. The congruence 3^h₀|(C+2^a(3/2)^r n) determines one seed class modulo 3^(h₀−r), with exact v₃(n)=v because h₀>H. Combine it by CRT with n≡−1 mod 2^r or, for r=1,2, with any level of the long (110)^k ascent. The required run of r odd steps is then genuine, and the first r steps have no descent. On that progression the reverse path is simple for sufficiently large n: different intermediate affine slopes are distinct by unique factorization of 2 and 3; any accidental equality holds for at most one n. So the rival first meets the original r-step arm at its marked landing (an earlier common vertex would force the reverse path to revisit that landing along the original incoming edge, or use the wrong final edge).

| v₃(n) | First landing: a,h₀ | Second landing: a,h₀ |
|---:|---:|---:|
| 0 | 2,5 | 12,23 |
| 1 | 4,8 | 24,44 |
| 2 | 10,19 | 6,13 |
| 3 | 28,49 | 60,105 |
| 4 | 82,142 | 222,382 |

At v=2 the second landing can therefore be strictly cheaper than the first in this restricted model: 19 rather than 29 total reverse steps. The optimizing cylinders for two different landings need not coincide. At the first landing the minimum total is asymptotic to (1+log(2)/log(3/2))·3^v. A proof by uniformly short one-switch receipts is therefore impossible even just there, while the same algebra manufactures actual pre-drop smaller joins after the exponentially long initial doubling segment. This does not bar alternating inverse words or later landings.

```js
function minimum(r,v){
 const R=BigInt(r), H=BigInt(r+v), p=3n**H, q=3n*p, B=2n**R;
 let c=3n**R-B,a=0;
 do { c=2n*c%q; a++; } while((c+B)%p!==0n||(c+B)%q===0n);
 let h=r,L=1n,M=2n**BigInt(a);while(L<=M){L*=3n;M*=2n;h++;}
 return [a,h];
}
const want=[[[2,5],[12,23]],[[4,8],[24,44]],[[10,19],[6,13]],[[28,49],[60,105]],[[82,142],[222,382]]];
for(let v=0;v<want.length;v++)if(String([minimum(1,v),minimum(2,v)])!==String(want[v]))throw Error(v);
```
