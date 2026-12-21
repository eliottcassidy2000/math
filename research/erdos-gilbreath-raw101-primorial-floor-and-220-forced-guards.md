# Counting distinct guards forces a 1,796-digit raw101 modulus

For the fixed raw101 phase use [Euclid's 3,961 integer hole weights and 551-guard lower bound](https://github.com/eliottcassidy2000/math/blob/ef7ff8276867be07108523e9a2cbfde8edf079d5/research/euclid-gilbreath-raw101-fitted-weight-551.md). Every added guard is a *distinct* prime above 101, and all odd primes through 101 are already in the base. Thus the least possible product permitted by cardinality alone is the odd primorial through 4,217, the 551st extra prime. It has **1,796 decimal digits** (leading digits 661558322427). This raises [the unrestricted 1,786-digit price-dual floor](https://github.com/eliottcassidy2000/math/blob/7dba2b93068db4ac6e36b5592cf818d79f51aa37/research/hardy-gilbreath-raw101-paired-height-256-bit-prices.md) by ten digits. At ceiling 4,217 the modulus of any full panel is *forced* to be that primorial; existence at that ceiling is not asserted. If parity is included in the modulus, an additional factor of two cannot weaken the floor.

## The near-minimal panels have mandatory primes, not just a minimum size

Let (c_1ge c_2gecdots) be the capacities, (W=37,915,506), and set (s_k=sum_{ile k}c_i-W). A prime with capacity (c>c_{k+1}+s_k) is mandatory in every (k)-guard panel: omitting it reduces the best possible sum by at least (c-c_{k+1}). Beyond 17,299, each prime meets at most one live hole per class, so capacity is at most (w_{max}=15,495). Replacing (r) members of a top-(k) list by primes from this tail reduces total supply by at least (r(c_k-w_{max})).

| Guards (k) | Slack (s_k) | Mandatory primes | Maximum number above 17,299 | Decimal digits at least |
|---:|---:|---:|---:|---:|
| 551 | 21,037 | **220** | **1** | **1,796** |
| 552 | 54,407 | 102 | 3 | 1,800 |
| 553 | 87,777 | 63 | 4 | 1,804 |
| 560 | 321,364 | 4 | 17 | 1,829 |

For (k=551) the mandatory set is exactly the **certificate's** marked set (c_p>54,407), not an assertion that no other primes can be forced by stronger methods. In the same case every actual panel obeys
[
 (	ext{top-551 capacity}-	ext{chosen capacity})
 +(	ext{chosen capacity}-	ext{chosen class mass})
 +(	ext{chosen class mass}-	ext{union mass})le21,037 .
]
This lets any future search spend one common budget on missing high-capacity primes, nonoptimal residues, and overlaps.

## Replay

Run the [pinned weight replay](https://github.com/eliottcassidy2000/math/blob/ef7ff8276867be07108523e9a2cbfde8edf079d5/research/euclid-gilbreath-raw101-fitted-weight-551.md), retaining `CP.push([p,Math.max(...s)])` as well as its original capacity array `C`. Then:

```js
CP.sort((a,b)=>b[1]-a[1]);
const pr=p=>{for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p>=3&&(p&1)===1;};
let prod=1n,k=0;
const want=new Map([
 [551,[4217,21037,220,1,1796]],
 [552,[4219,54407,102,3,1800]],
 [553,[4229,87777,63,4,1804]],
 [560,[4271,321364,4,17,1829]]
]);
for(let p=3;k<560;p+=2)if(pr(p)){
 prod*=BigInt(p);
 if(p<=101)continue;
 ++k;if(!want.has(k))continue;
 const T=CP.slice(0,k).reduce((n,x)=>n+x[1],0)-sum;
 const F=CP.slice(0,k).filter(x=>x[1]>T+CP[k][1]).length;
 const J=Math.floor(T/(CP[k-1][1]-Math.max(...w)));
 if([p,T,F,J,prod.toString().length].join()!==want.get(k).join())throw Error("replay");
}
```

No primality at the 101 marked sites, least positive CRT start, or Gilbreath conclusion is implied.
