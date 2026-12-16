# The first spill has a negative ancestor chart, and its first odd parent stays minimal

This extends the positive spill family from the period-three Collatz orbit through −5, −7, −10. Use the shortcut map. Let m≥1 with m≡1 mod 8 and x=8^k m−5. For k≥1 the word 110 repeats k times, reaching 9^k m−5. The first ensuing halving gives
```
z=(9^k m−5)/2.
```
Its incoming edge from the marked orbit is even. A fresh inverse route from z must therefore start with the odd parent
```
b=(2z−1)/3 = 3^(2k−1)m−2.
```
This note proves that **b itself is the smallest positive source among all fresh routes** of lengths at most 40 for every k≥10, at most 50 for every k≥13, and at most 60 for every k≥16. Since b>x for k≥10, none of these fresh routes is a descent receipt. These statements are uniform in m and across the unbounded k range. They do not concern later spills or other meeting points.

## Exact affine shadow

Set D=3^(2k−1)m, so b=D−2. Run the rest of the inverse word on the integer reference −2. Equivalently run on its positive magnitude a=2 using the inverse branches of the minus shortcut:
```
E(a)=2a,              O(a)=(2a+1)/3.
```
If a reference word of length d contains o odd moves, its gain is g=2^d/3^o. The actual positive output is y=gD−a. While a prefix has consumed strictly fewer than 2k−1 odd moves, the active difference is still zero mod 3, and *both charts give exactly the same next odd-branch legality*. Even branches are always legal. This is equality of word domains, not just an endpoint congruence. It explains why the negative center −5 is useful and why it must not be confused with the negative ancestor reference −2: the first halving and the changed incoming edge transform one into the other. Reflection moves the latter into the actual 3x−1 predecessor tree.

An exact census from a=2 gives:

| Remaining length cap | All reference prefixes | Max odd moves | Max odd moves before the last level |
|---:|---:|---:|---:|
| 39 | 230,875 | 19 | 19 |
| 49 | 4,101,499 | 25 | 24 |
| 59 | 72,836,563 | 31 | 30 |

Every nonempty reference prefix through depth 59 has gain **at least 4/3** (sharp at EO). The shadow therefore covers lengths 50 and 60 with the asserted k cutoffs. It covers 40 when k≥11. For k=10, any departure can only occur at the last step: the 19th odd move cannot occur before depth 38. One additional odd move at depth 39 has gain 2^39/3^20>4/3, so the same gain bound survives even on this released branch.

For actual positive inverses, E sends y to 2y and O sends y to (2y−1)/3. Normalizing the additive loss by the gain at each odd move gives
```
y = g (b − Σ_{odd steps i} 1/(3g_i)).
```
Every summand is at most 1/4. Hence y≥g(b−o/4)≥b whenever b≥o, because g≥4/3. In these ranges b≫60. The empty suffix gives b itself. Direct comparison gives b−x=m(3^(2k−1)−8^k)+3>0 for k≥10.

## Link to the twenty-step compiler and the aliquot archive

The [twenty-step compiler](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/research/collatz-bidirectional-receipt-compiler-through-twenty.md) tests a direct forward drop and an inverse receipt anchored at x. Here there is a definite residual progression for each k≥7: impose 8^k m≡5 mod 3 while keeping m≡1 mod 8. The first 20 steps have no drop, since they are within the expanding 110 blocks. The anchored inverse tree at x has **only doublings at any depth**, because x is divisible by three. So the compiler misses this entire progression. A lateral receipt at z is a different target fibre, and the shadow tells exactly where short searches there fail as well.

The [aliquot inverse-table archive](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/session69_prime_ports_power_aliquot_20261026/session69-aliquot/REPORT.md) likewise distinguishes an empty target fibre from a missing branch. Its s(8)=7 and s(9)=4 are separate from the 2^3 and 3^2 in 9/8; those coincidences do not transport divisors into parity steps. The reusable part is the inverse-address test: solve branch eligibility before using height or declaring a collision. The signed square pages and their first-hit marks can preserve this distinction by attaching both the marked source and the first incoming edge to the landing z.

## Exact replay

```js
const max=Array(60).fill(0),num=Array(60).fill(0);
function walk(a,o,d){
 num[d]++;max[d]=Math.max(max[d],o);
 if(d===59)return;
 walk(2n*a,o,d+1);
 if((2n*a+1n)%3n===0n)walk((2n*a+1n)/3n,o+1,d+1);
}
walk(2n,0,0);
for(let d=1;d<=59;d++)if(3n*(1n<<BigInt(d))<4n*3n**BigInt(max[d]))throw Error("gain");
for(const [d,M,P,C] of [[39,19,19,230875],[49,25,24,4101499],[59,31,30,72836563]]){
 if(Math.max(...max.slice(0,d+1))!==M||Math.max(...max.slice(0,d))!==P||num.slice(0,d+1).reduce((a,b)=>a+b,0)!==C)throw Error("shadow census");
}
if(Math.max(...max.slice(0,38))!==18||3n*(1n<<39n)<=4n*3n**20n)throw Error("released branch bound");
```

This is a finite-depth, infinite-family obstruction, not a claim that fresh rivals never exist or that Collatz is settled.
