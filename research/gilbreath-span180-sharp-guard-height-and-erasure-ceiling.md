# Both actual span-180 Gilbreath witnesses: sharp guard ceilings

The [two actual five-bit span-180 tapes](https://github.com/eliottcassidy2000/math/blob/be6970c50fcdb824089821d5f0a0a62b6d0d18a8/research/littlewood-gilbreath-actual-span180-optimum-and-span324-all-phase-exclusion.md) have exact factor-guard height thresholds. A guard is a chosen prime, certifying an omitted site by divisibility. A trusted parity check removes the even omitted values from the guard problem. If parity is erasure-prone it is counted as prime guard 2. The marked prime values are checked separately.

| Start | No erasure | One erasure, parity trusted | One erasure, parity erasable |
|---:|---:|---:|---:|
| 26,159,526,092,417 | 2,378,273 | 8,719,842,030,841 | 13,079,763,046,241 |
| 57,115,050,239,237 | 852,613 | 19,038,350,079,799 | 28,557,525,119,677 |

The **later** tape is cheaper without erasures but the **earlier** one is cheaper with one erasure in either parity convention. No two-erasure certificate exists in either tape, even when parity is trusted. For example, the earliest tape's omitted +50 is the semiprime 2,378,273·10,999,379, and the later tape's omitted +174 is 852,613·66,988,247.

## Exact criterion and joint optima

With h flagged erasures each omitted value needs d=h+1 distinct prime divisors in the bank. If some omitted value has fewer than d, no height can suffice. Otherwise the exact height is the maximum, over omitted values, of the d-th smallest prime divisor. Necessity is per hole and sufficiency uses the union of the d least divisors per hole. For the one-erasure thresholds above, the forcing offsets are +106, +65, +160, +117 respectively as one reads across those two columns by rows.

Each listed height is compatible with the minimum number of selected guards, even though it was computed without minimizing count. Any prime strictly above the height is also above 180, so occurs at most once among the omitted sites. In a minimum-cardinality bank such a prime is necessary at its lone hole (otherwise delete it). Some one of that hole's d least primes has not been selected there, so replace the high private guard with this prime. The swap retains coverage everywhere without increasing count. Repetition removes every out-of-range guard, proving compatibility. This is the [span-116 private guard principle](https://github.com/eliottcassidy2000/math/blob/464224edc1fdd009bc56e0331a2693e0699dff64/research/gilbreath-span116-one-erasure-guard-pareto-census.md) applied to the new witnesses. It does not claim a value for the minimum count itself.

Exact integer factor replay (execute inside a function or IIFE):
```js
const V=[[26159526092417,[0,2,12,20,86,90,92,102,174,176,180]],[57115050239237,[0,2,12,84,86,90,92,102,110,176,180]]];
let lim=Math.floor(Math.sqrt(V.at(-1)[0]+180)),b=new Uint8Array(lim+1),P=[];
for(let p=2;p<=lim;p++)if(!b[p]){P.push(p);if(p*p<=lim)for(let j=p*p;j<=lim;j+=p)b[j]=1;}
const F=x=>{const a=[];for(const p of P){if(p*p>x)break;if(x%p===0){a.push(p);do{x/=p;}while(x%p===0);}}if(x>1)a.push(x);return a;};
const out=[];for(const [N,T] of V)for(const parity of ["trusted","erasable"]){const rows=[];for(let j=1;j<180;j++){if(T.includes(j)||parity==="trusted"&&j%2)continue;rows.push([j,F(N+j)]);}
for(let d=1;d<=3;d++){const fail=rows.filter(([j,r])=>r.length<d);const H=fail.length?null:Math.max(...rows.map(([j,r])=>r[d-1]));out.push({N,parity,d,H,attain:rows.filter(([j,r])=>r[d-1]===H),fail:fail.length,example:fail.slice(0,2)});}}return out;
```

These are interior consecutive-prime witnesses and their certification costs, not a first-drop result at the leading prime 2.
