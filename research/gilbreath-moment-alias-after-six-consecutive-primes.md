# The anchored alias can keep the first six consecutive primes

The [previous fixed-wheel model](https://github.com/eliottcassidy2000/math/blob/21ce7cd920ed9fb851fcd8f351d773efee76acfe/research/gilbreath-anchored-moment-alias-survives-any-fixed-wheel.md) kept 2,3 but skipped the primes before its next label. The gap word (1,2,2,4,2), giving the **true prime prefix 2,3,5,7,11,13**, can be used instead. Both synthetic continuations pass the fixed wheel {3,5,7,11} from 13 onward, match arbitrarily many fixed indexed gap moments and any fixed pointwise congruence, and have odd apices 1 and >1 at every sufficiently large dyadic depth.

Fix m≥1 and M≥1. Choose C divisible by 8, M, 3, 5, 7 and 11, with C>2^(m+6)+1. With gaps indexed 0 through n, use
```
a = (1,2,2,4,2,C,2C,3C,…),  bᵢ=aᵢ+C cᵢ,
Σ cᵢ zⁱ = z^(n−m)(z−1)^m.
```
As before this gives positive gaps for sufficiently large n, maximum O_(m,M)(n), equal moments of degrees 0 through m−1, and matching gaps mod M. Labels from 13 onward are 13 mod each wheel prime, for both tapes. More generally 13 can be kept a unit at any prescribed finite prime bank not containing 13 by putting its primes other than 2 into C. This is a fixed-anchor survival test on the continuation, not a claim that the full true prime prefix forms an admissible translation pattern.

## Cooling the actual prime prefix

For the unedited tape, row two begins (1,2,0,C−4,2,0,…). When x≥8, four folds send (1,2,0,x,2,0,…) to (1,2,0,x−8,2,0,…); this follows by four applications of absolute difference. As 8 divides C, row C/2−2 therefore has x=4. Two more steps give (1,2,2,0,2,0,…), thereafter a four-cycle with leading 1 and all entries ≤2. In particular the baseline apex is 1 for n≥C/2.

## Restart the quotient

Choose T a multiple of eight at least C/2, fixed as n grows. Start the integer comparison rule on the gap row (0,0,0,0,0,1,2,3,…) + c. At row T replace its first five entries by zero and continue the comparison rule. The true entries at columns ≥5 equal C times the comparison entries at row T and thereafter: their past cones avoid the initial five gaps and their future updates never look left. In the unedited case the comparison row after this replacement is all zero (the arithmetic tail vanishes at fold two). In the edited case, by finite propagation neither left strip sees the edit before row n−m−4. At row n−m−5 the error between the true row and C times the comparison row is thus at most 2 across all columns: the left strip is still in the cooled baseline and the rest is exact. Each subsequent absolute-difference step at most doubles the supremum error. At the apex the error is at most 2^(m+6).

The unmodified comparison at dyadic depth n reads just the endpoints by Rule 90: 0 and n−4+1, giving odd parity. Changing its first five entries at row T cannot alter that bit. In fact n−T is divisible by eight, so only indices divisible by eight in row T can affect the final parity. Among the replaced entries only column zero matters. Its original parity is zero: T is divisible by eight too, and every initial proxy entry at an index divisible by eight is even up to the edit, which is too far right to enter this cone at time T. Thus the corrected comparison apex is odd, hence at least one. The true modified apex is at least C−2^(m+6)>1 and is itself odd.

For m=4, M=8, C=9240 and n=8192, the literal values are 1 and 9227. The tape is only certified consecutive **through 13**; the first synthetic gap after 13 is already 9240, so this is not a counterexample for the prime sequence. It shows exactly why retaining this genuine prefix and passing any such fixed wheel still need an additional consecutiveness constraint.

```js
function test(m,n,C,M){
 const pref=[1,2,2,4,2],a=Array.from({length:n+1},(_,i)=>i<pref.length?pref[i]:C*(i-4)),b=a.slice(); let z=1;
 for(let j=0;j<=m;j++){b[n-m+j]+=C*((m-j)%2?-1:1)*z; z=z*(m-j)/(j+1);}
 const ap=x=>{x=x.slice();for(let i=x.length-1;i;i--)for(let j=0;j<i;j++)x[j]=Math.abs(x[j+1]-x[j]);return x[0];};
 const toP=x=>{let u=[2];for(const v of x)u.push(u.at(-1)+v);return u;};
 const aa=toP(a),bb=toP(b),Q=[3,5,7,11,13,17,19,23];
 if([aa,bb].some(t=>t.slice(5).some(z=>Q.slice(0,4).some(p=>z%p===0))))throw Error("wheel");
 for(let j=0;j<m;j++)if(b.reduce((s,x,i)=>s+BigInt(x-a[i])*BigInt(i)**BigInt(j),0n)!==0n)throw Error('moment');
 if(a.some((x,i)=>(x-b[i])%M))throw Error("congruence");
 return [ap(a),ap(b)];
}
if(String(test(4,8192,9240,8))!=="1,9227")throw Error("fixture");
```
