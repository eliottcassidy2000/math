# Two gap moments, span, and signed parity still miss the apex

In the [first-moment comparison](https://github.com/eliottcassidy2000/math/blob/bcaf7f79f1906f85ba50ae94f68180bb14bdd73c/research/gilbreath-prime-2-fixed-span-first-moment-width-six-family.md), two all-prime rows starting at 2 agree on one gap moment, total span, comparison signs, and parities without sharing the apex. There are also pairs with **both** first and second gap moments fixed.

## Minimum width

Take
```
2, 3, 41, 131, 137, 277  → apex 1
2, 3, 43, 127, 139, 277  → apex 3
```
Index the five gaps by 0,…,4. The row change on the three free top entries is (2,−4,2), so the gap change is (0,2,−6,6,−2). This is a third finite-difference stencil and annihilates index powers 0,1,2. The shared three gap statistics are (275,796,2692). Equal top parity propagates to every row. The complete comparison sign words by depth, reading differences as right minus left, are `+++++; ++-+; +++; ++; +` for both rows. The penultimate rows are (17,18) and (23,26). On this sign chamber the apex for (2,3,x,y,z,u) is 13−4x−2y+z+u, whose change on the three-entry stencil is 2.

Width six is minimal with 2,3 and the last entry pinned: summation by parts turns the first and second gap moments into two linear constraints on the free top values, with coefficient rows spanning 1 and the position index. At width at most five there are at most two free positions, leaving no nonzero change. Trial-division enumeration also gives 277 as the first possible common last prime at width six. The replay visits 381,391 rows up to its first collision.

## Six pinned actual primes

A second example holds all of (2,3,5,7,11,13) fixed:
```
2, 3, 5, 7, 11, 13, 59, 71, 101, 107  → apex 3
2, 3, 5, 7, 11, 13, 61, 67, 103, 107  → apex 1
```
The same stencil gives gap moments (105,586,3514); the full sign words are `+++++++++; +=+-+-+-; -+=+--+; +-+-+-; ++--+; +-+-; --+; +-; +`. The penultimate rows are (5,8) and (7,8). Both pairs skip primes and are not Gilbreath counterexamples.

```js
const P=[];for(let x=2;x<=277;x++)if(P.every(q=>q*q>x||x%q))P.push(x);
function receipt(a) {
 let d=a.slice(), signs=[];
 while(d.length>1){d=d.slice(1).map((v,i)=>v-d[i]); signs.push(d.map(x=>x<0?"-":x?"+":"=").join(""));d=d.map(Math.abs);}
 const gaps=a.slice(1).map((v,i)=>v-a[i]);
 return [d[0],signs.join(";"),[0,1,2].map(k=>gaps.reduce((s,v,i)=>s+i**k*v,0)).join(",")];
}
let tested=0;
search: for(let e=5;e<P.length;e++){
 const seen=new Map();
 for(let i=2;i<e;i++)for(let j=i+1;j<e;j++)for(let k=j+1;k<e;k++){
  const a=[2,3,P[i],P[j],P[k],P[e]], [v,...sig]=receipt(a);tested++;
  if(v!==1&&v!==3)continue;
  const key=JSON.stringify(sig);
  if(seen.has(key+(4-v))){console.log(P[e],a,seen.get(key+(4-v)),tested);break search;}
  seen.set(key+v,a);
 }
}
for(const a of [[2,3,5,7,11,13,59,71,101,107],[2,3,5,7,11,13,61,67,103,107]])console.log(receipt(a));
```

Compare the [rank test for arbitrary moment pins](https://github.com/eliottcassidy2000/math/blob/61cfe08a7986d92fa91e2019559278d8066ec798/research/littlewood-gilbreath-moment-pins-exact-lattice-criterion.md), the [prime-window alias with one moment](https://github.com/eliottcassidy2000/math/blob/61cfe08a7986d92fa91e2019559278d8066ec798/research/littlewood-gilbreath-moment-pins-exact-lattice-criterion.md), and the [Erdős stencil moment construction](https://github.com/eliottcassidy2000/math/blob/280ce44ff75c720d42b2a867493f6992caf863fb/research/riemann-erdos-abc-weight-five-conic-stencils.md). The finite-difference stencil is an exact algebraic bridge; the prime realization and sign inequalities remain separate conditions.
