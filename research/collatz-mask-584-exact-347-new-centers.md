# Exactly 347 new CRT centers after the forced mask-584 stock

For the 888-read repeated-increment bank at distance 192, [Neményi's center census and greedy cover](https://github.com/eliottcassidy2000/math/blob/d4f61c71be68b98985ef3aad3f36d821d2497830/research/collatz-mask-584-forced-centers-cross-mask-reuse.md) already attain the exact minimum **347 additional centers, 419 in total** on both rails. This concerns that prescribed mask multiset and nonexceptional prime tests (one center per condition), after imposing the same 72 forced mask-584 centers. It is not an optimization over all distance-192 codes or over exceptional small primes.

## Dual certificate without solving a covering problem

Assign price two to residual products of masks 3, 5, 9, 386, 72, 208, 48; price one to masks 36 and 768; price zero otherwise. Residual demand then costs 870 on either rail. For a center C let w(C) be the sum of these prices over all its available products, after removing the seeded centers. Taking C covers value at most 2 plus its one-time excess max(0,w(C)−2). Among the unseeded centers, the whole excess budget is 177 on either rail, from exactly 76 centers:

| Price w(C) | 4 | 5 | 6 | 8 |
|---|---:|---:|---:|---:|
| Centers | 64 | 1 | 10 | 1 |

Thus 870≤2n+177, so n≥347. The earlier greedy 347-center construction proves equality. This uses an aggregated price per center; pricing masks 5 and 386 separately misses the forced competition with the other masks.

**Rigidity.** At equality the doubled inequality has only one unit of slack. Every one of the 76 centers in the table is mandatory (omitting one loses at least two units). Among selected centers, at most one has price less than two, and it cannot have price zero. Besides covering the demands, the selected centers cannot collectively make more than one extra *weighted* product available. None of these deductions asserts that every available product at a selected center must be read: unpriced products may be abundant.

## Exact audit using the published census

Append the following to the [linked Node replay](https://github.com/eliottcassidy2000/math/blob/d4f61c71be68b98985ef3aad3f36d821d2497830/research/collatz-mask-584-forced-centers-cross-mask-reuse.md) (or run it after its definitions of census and cover). It adds no optimization.
```js
const prices=new Map([[3,2],[5,2],[9,2],[386,2],[36,1],[72,2],[208,2],[48,2],[768,1]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const neg of [false,true]){
 const [,,,,G0]=census(neg); // forced centers keyed by product at slope 4752/242
 const [,d,used]=cover(neg),G=census(neg)[3], w=new Map();
 for(const [P,[a,n]] of G){
  if(!prices.has(a)||(P*4752%n===0&&G0.has(P*4752/n)))continue;
  const h=gcd(P,n),k=[P/h,n/h].join("/");
  w.set(k,(w.get(k)??0)+prices.get(a));
 }
 const need=d.reduce((s,[a,n])=>s+n*(prices.get(a)??0),0);
 const bonus=[...w.values()].reduce((s,t)=>s+Math.max(0,t-2),0);
 const hist=[4,5,6,8].map(v=>[...w.values()].filter(x=>x===v).length);
 if(need!==870||bonus!==177||String(hist)!=="64,1,10,1"||
    [...w.values()].some(v=>v>2&&![4,5,6,8].includes(v))||
    used.length!==Math.ceil((need-bonus)/2))throw Error("weighted center cover");
}
```

For an independent check on the upper construction, the one half-integral row of the LP relaxation can also be rounded up without breaching a center-capacity bound. The simple price proof explains why the greedy count is sharp without assuming any property of that numerical relaxation.