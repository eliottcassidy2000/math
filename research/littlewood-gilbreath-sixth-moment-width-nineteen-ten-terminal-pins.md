# Sharp width nineteen with first two and last ten prime values pinned

The [two-sided moment threshold](https://github.com/eliottcassidy2000/math/blob/f9f3ff65f07eb8e449f1dcc5371a485b948f3a61/research/gilbreath-two-sided-pins-sharp-moment-width.md) shows that six gap moments with both ends pinned require width at least 19 for a two-unit apex gap. This width is attained by two all-prime lists starting with **2,3** and sharing not merely the last two entries but the **last ten**:

```
2, 3, 43, 61, 521, 619, 1259, 1307, 1453, 1811, 2141, 2179, 2377, 2897, 3511, 4217, 5009, 5407, 5647 -> 3
2, 3, 41, 73, 491, 659, 1229, 1319, 1451, 1811, 2141, 2179, 2377, 2897, 3511, 4217, 5009, 5407, 5647 -> 1
```

All 19 entries in both rows were trial-divided to their square roots. The complete comparison signs match and are all strict. The parity data agree at every depth. The exact gap variation is
```
0, -2, 14, -42, 70, -70, 42, -14, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0
```
so its moments 0 through 6 vanish by the seventh-difference identity and were also checked by exact integer summation. The pair was found by continuing the [width-ten order-six pair](https://github.com/eliottcassidy2000/math/blob/02c432b6966522b85cd2492f0512ae756a925ec5/research/littlewood-gilbreath-width-ten-prime-2-moments-four-through-six.md) with nine common primes, retaining the common signs on every new right edge. No claim of endpoint minimality is made.

Ten terminal pins are maximal at width 19 with the first two entries also pinned. Indeed write the difference of the two prime rows as u_i. The endpoints vanish. Discrete summation by parts converts the seven gap moments into six independent moments of u_i of degrees 0,…,5, because the degree-zero gap moment is already the common span. With eleven terminal pins and the first two pinned, at most six interior u_i can vary; the Vandermonde matrix then forces every u_i=0. The construction leaves seven interior entries, the minimum needed for a nontrivial moment ambiguity here.

These lists skip primes, so this is a sharp-width prime-valued alias, not a counterexample on the consecutive prime sequence.

```javascript
const A=[2,3,43,61,521,619,1259,1307,1453,1811,2141,2179,2377,2897,3511,4217,5009,5407,5647], B=[2,3,41,73,491,659,1229,1319,1451,1811,2141,2179,2377,2897,3511,4217,5009,5407,5647];
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
if (![...A,...B].every(prime)||A.slice(-10).join()!==B.slice(-10).join()) throw Error("pin");
const diff=A.slice(1).map((x,i)=>(B[i+1]-B[i])-(x-A[i]));
for(let k=0;k<=6;k++) if(diff.reduce((s,x,i)=>s+BigInt(x)*BigInt(i)**BigInt(k),0n))
 throw Error("moment");
let a=A,b=B;
while(a.length>1){
 if(a.some((x,i)=>(x-b[i])%2))throw Error("parity");
 const x=a.slice(1).map((v,i)=>v-a[i]), y=b.slice(1).map((v,i)=>v-b[i]);
 if(x.some((v,i)=>v===0||Math.sign(v)!==Math.sign(y[i])))throw Error("sign");
 a=x.map(Math.abs); b=y.map(Math.abs);
}
if(a[0]!==3||b[0]!==1)throw Error("apex");
```
