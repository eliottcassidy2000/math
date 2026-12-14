# A shared right tail realizes every allowed distance schedule

[Euler's distance budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) shows that two integer left tracks under a shared right driver can only lose an even amount of distance; a strict straddle is exactly a positive loss. The converse is exact for positive integer half-gap words. Every nonincreasing nonnegative distance schedule with fixed parity, starting from the gap between two specified positive left seeds, is realizable by one common positive right word. In particular, two tracks starting at distance D congruent modulo M and remaining congruent on **every** observed row can have exactly as many as floor(D/lcm(M,2)) strict sign splits. There is an actual consecutive-prime example with two such invisible splits.

## Converse construction

At a step with sorted left track values a<c and requested decrease 2s>0, place the next driver at b=a+s. Because s≤(c−a)/2 the push is a strict straddle, and the sorted output gap is c−a−2s. For no decrease choose b>c, which also keeps the track values positive. If the tracks already coincide, choose b strictly above their common value. Hence all driver entries can be positive and the final track values can also stay positive, even in a merge.

To realize that driver by one right word, let its entries be b_0,…,b_(r−1). Set the initial right half-gaps to
```
a_j = sum_(i=0)^j binom(j,i)b_i.
```
The row at depth k has right entries sum_(i=0)^j binom(j,i)b_(i+k): adjacent differences give the shift by Pascal, and are positive, so the absolute values never change them. Its first entry is b_k. This proves actual realization inside the integer fold, not just a recurrence using independently imagined drivers.

For all-row congruence the distance is a multiple of M at each row. Each positive loss is therefore a multiple of both 2 and M. Spend exactly lcm(M,2) at each desired strict step and use steps with zero decrease anywhere else. The theorem follows, including the possible final nonzero residual when M and D are odd. This sharpness construction assumes positive integer tapes, not that all such patterns arise on primes.

## An actual alias that survives two strict straddles

Use the blocks
```
22391, 22397, 22409, 22433
85751, 85781, 85793, 85817
```
Their prime labels agree coordinatewise mod 12. The half-gap words are (3,6,12) and (15,6,12), and the common right driver is (6,6). The left tracks are respectively (3,3,3) and (15,9,3), so the signed comparisons differ at both steps despite equal left residues mod 6 on all three rows. They spend the optimal distance schedule 12→6→0, and merge at the positive height 3.

Hand replay for consecutiveness and the driver:
```js
const blocks=[[22391,22397,22409,22433],[85751,85781,85793,85817]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const P of blocks){
 const Q=[];for(let x=P[0];x<=P.at(-1);x++)if(prime(x))Q.push(x);
 if(P.join()!==Q.join())throw Error('prime block');
 const g=P.slice(1).map((v,j)=>(v-P[j])/2),[a,b,c]=g;
 console.log([a,Math.abs(a-b),Math.abs(Math.abs(a-b)-Math.abs(c-b))]);
}
if(blocks[0].some((x,i)=>(x-blocks[1][i])%12))throw Error('labels');
```

This is the shared-right-tail case only. It does not assert an arbitrary prime realization or bound the length of prime-wall divisible runs.
