# Two deeper eta cells can alias on actual prime blocks at distinct scales

The [two-gap first-row inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md) cannot be moved one row down. At depth two, two consecutive readings already collide even on actual consecutive prime blocks:

| Consecutive primes | Ordinary second row | Eta second row |
|---|---|---|
| 6257,6263,6269,6271 | (0,4) | (3,2088) |
| 12491,12497,12503,12511 | (0,2) | (3,2088) |
| 19,23,29,31 | (2,4) | (6,8) |
| 37,41,43,47 | (2,2) | (6,8) |

Here Q(p)=(p²−1)/24. In the small pair both ordinary half-rows are primitive, so primitivity alone does not replace the [quantitative noise condition](https://github.com/eliottcassidy2000/math/blob/52e99c2ae193cd07aa9b321e66bf764155642605/research/gilbreath-eta-projective-blind-anchor-sharp-radius.md). In the large pair the half-rows have distinct gcds; exact numerical precision cannot repair that collision.

## An admissible family

Use start P with gaps (6,6,2), or Q with gaps (6,6,8), with P,Q positive. The 24-scaled depth-two eta rows are (72,8P+56) and (72,4Q+148). These expressions follow by subtracting consecutive squared-gap values, g(a+b), and taking the known sign of the second comparison on each rail. Hence Q=2P−23 gives exact equality at arbitrarily large formal scales; P=6257 gives the displayed real prime example.

The eight linear forms in P for the two blocks are jointly prime-admissible. At primes 2,3,5,7 the allowed starting classes are {1},{2},{2},{3,4,6}; at larger primes fewer than p classes can be forbidden. The prime-tuples conjecture would therefore give collisions at arbitrarily large prime heights, in fact among *consecutive* blocks. To force consecutivity assign one spare prime independently to each skipped odd address in each block. An omitted form is not proportional to a required form: within a block the offsets differ, and across blocks slopes 1 and 2 have incompatible intercept parity for proportionality. Pick the spare primes outside all their cross determinants. Then the CRT choices force omitted forms composite without killing a required form, and leave the required tuple admissible in the resulting progression. The displayed examples are unconditional; the infinitude claim is conditional.

```js
const D=a=>a.slice(1).map((x,j)=>Math.abs(x-a[j]));
const prime=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>=2;};
for(const [P,g,A,B] of [
 [6257,[6,6,2],[0,4],[3,2088]],[12491,[6,6,8],[0,2],[3,2088]],
 [19,[4,6,2],[2,4],[6,8]],[37,[4,2,4],[2,2],[6,8]]
]){
 const v=[P];for(const h of g)v.push(v.at(-1)+h);
 const actual=[];for(let x=P;x<=v.at(-1);x++)if(prime(x))actual.push(x);
 if(actual.join()!==v.join()||D(D(v)).join()!==A.join()||
    D(D(v.map(x=>(x*x-1)/24))).join()!==B.join())throw Error(v);
}
const F=[[1,0],[1,6],[1,12],[1,14],[2,-23],[2,-17],[2,-11],[2,-3]];
const S=[2,3,5,7].map(p=>Array.from({length:p},(_,i)=>i).filter(i=>F.every(([a,b])=>(a*i+b)%p)));
if(JSON.stringify(S)!=="[[1],[2],[2],[3,4,6]]")throw Error(S);
```
