# Twenty-five global arithmetic actions for the rank-free cap-67 chain

Fix the original [132,273-jump chain and wheel through 31](https://github.com/eliottcassidy2000/math/blob/b0e4a1e84a2f67a05249fbff835410b0f82da76e/research/littlewood-gilbreath-rank-free-sharp-caps67-and66.md) for depth ten. The exact number of additional unit-cost actions is **25** if an action can be a global divisibility screen or one unindexed prime witness. An optimal bank has **21 screens and four primes**. The [optimal named-site budget](https://github.com/eliottcassidy2000/math/blob/e389d45d2b2e7693a25dbea4fa4d951284d029e4/research/nemenyi-gilbreath-rank-free-minimal-site-witnesses-34-44.md) is 34 for the same chain, but charges every composite endpoint separately. A global screen is not one divisibility test: it applies the selected divisor wherever it occurs among candidate endpoints.

The selected bank is:
```
screens: 43, 47, 53, 59, 73, 97, 107, 131, 163, 191, 349, 401, 557, 701, 733, 881, 1031, 1217, 1559, 1667, 2003
extra primes: 4652579, 4652581, 4652603, 4652617
```
Adding these divisors to the wheel and the four primes to the chain's skip-prime observer independently passed the fixed-witness replay for every row through ten, including sharp cap 67. No candidate primality oracle is needed for the verifier beyond the listed arithmetic. Ranks, indexed parity, and exact gap reads are not assumed.

## Lower bound in the fixed model

Enumerate the same **17,507** positioned bad words as the named-site audit, before additional screenings. For every composite endpoint, include every prime factor as a global action, not just its least one. For every actual prime omitted inside a proposed gap, include its unindexed inclusion action. A composite modulus is dominated by any one of its prime factors, and a prime screen outside those endpoint factors never hits a word. Thus the finite action menu is complete. Exclude a site only when it is a proper multiple; the exception when the endpoint equals the screen's prime is retained. This enumeration gives **681** candidate actions.

Reduce the hitting demands by containment; **563** remain. Delete dominated actions of the same price; **100** remain. Use the exact forced-action/component search in the named-site replay, branching on every possible way to cover the current demand. The only residual nontrivial component has 232 demands, optimum 12, and 88,245 memoized masks, including its empty state. The globally optimal answer is 25, and independent coverage of every enumerated placed word checks the returned bank.

## Precise replay changes

In the named-site replay, use FIXTURE=1. Keep every part of the chain, proper-row cone filters, demand reduction and exact solver. Add the following helper, then replace the line adding composite endpoints by the nested factor loop. Type 1 now identifies a divisor instead of an endpoint.

```js
const cache=new Map();
function primeFactors(x){
 if(cache.has(x))return cache.get(x);
 let n=x, ans=[];
 for(let d=3;d*d<=n;d+=2)if(n%d===0){
  ans.push(d);while(n%d===0)n/=d;
 }
 if(n>1&&n<x)ans.push(n);
 cache.set(x,ans);return ans;
}
// Inside the loop on positioned words w:
for(const x of w)if(!prime(x))
 for(const q of primeFactors(x))z|=action(q,1);
```

For output use `const output=fmin(A).map(i=>menu[i])`. Check acceptance of a hit with:
```js
const hit=(w,[x,type])=>type
 ? w.some(y=>y!==x&&y%x===0)
 : w[0]<x&&x<w.at(-1)&&!w.includes(x);
if(output.length!==25||all.some(w=>!output.some(a=>hit(w,a))))throw Error("coverage");
```

This is an exact optimization for this observation cost and for this fixed sparse chain, not a lower bound for alternate chains, high-cost modular screens, or a binary height reset.
