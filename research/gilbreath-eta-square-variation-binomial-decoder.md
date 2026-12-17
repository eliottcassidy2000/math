# A variation bound for decoding the eta-square Gilbreath rows

The [eta-square decoder](https://github.com/eliottcassidy2000/math/blob/23b8cbe635ed8cabdc7347ceb5e92bb0fe7efb52/research/gilbreath-eta-square-transform-integer-decoder.md) uses endpoints P,P+R of a consecutive-prime block >3. Let q(p)=(p²−1)/24 and D be the adjacent absolute-difference operator. For each cell of positive depth t, the error bound improves to
```
|24 D^t q(p) − (2P+R) D^t p|
 ≤ binom(t−1, floor((t−1)/2)) R²/2 .
```
In addition, round to the nearest **even integer** rather than the nearest integer: every positive-depth cell on the odd prime block is even. Thus it suffices that the right-hand side be strictly smaller than 2P+R. This improves both the binomial factor (rather than 2^(t−1) at large depth) and the rounding tolerance. For a marked progression with common residue mod b, b replaces 2 in the spacing of valid rounded values.

Proof: subtract the affine fit of slope 2P+R. On the sorted sample, the quadratic residual decreases then increases, so the sum of absolute increments is at most R²/2 (twice the maximum depth of its trough below its endpoint values). The errors after one application of D are bounded coordinatewise by those increments. Each subsequent row error is bounded by the sum of two neighboring errors, by the reverse triangle inequality. Its iterated kernel is Pascal row t−1, so any cell error is at most its largest coefficient times the total variation. This starts after the first fold rather than repeatedly bounding a sup norm. The depth-two bound is attained on a three-term progression, including the source's actual primes 47,53,59.

This is not a leading-wall proof. It does not show that any particular distant high-depth cone controls the prime-2 wall. I independently verified the whole transformed triangles on the [actual fourteen-prime stride-8 block](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md) and the [actual twelve-prime four-exception block](https://github.com/eliottcassidy2000/math/blob/2f00e0ebf9e96bdf427e16cc7711d2f34a981e7e/research/fermat-gilbreath-actual-twelve-four-exception-five-trillion.md), including trial division at all odd positions in the respective spans.

```js
const blocks=[[352855109,352855117,352855123,352855133,352855141,352855147,352855157,352855163,352855169,352855177,352855187,352855193,352855201,352855211],[3009013774379,3009013774391,3009013774397,3009013774409,3009013774421,3009013774427,3009013774433,3009013774439,3009013774451,3009013774457,3009013774463,3009013774469]];
const C=(n,k)=>{let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b};
const abs=x=>x<0n?-x:x;
const D=a=>a.slice(1).map((v,i)=>abs(v-a[i]));
function prime(n){if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return n>1}
for(const B of blocks){
 const P=B[0],Q=B.at(-1),got=[];
 for(let n=P;n<=Q;n+=2)if(prime(n))got.push(n);
 if(got.join()!==B.join())throw Error("consecutivity");
 let x=B.map(BigInt), y=x.map(z=>z*z-1n),m=BigInt(P+Q), R=BigInt(Q-P);
 for(let t=1;t<B.length;t++){
   x=D(x);y=D(y);
   for(let i=0;i<x.length;i++){
     const error=abs(y[i]-m*x[i]),bound=C(t-1,Math.floor((t-1)/2))*R*R/2n;
     if(error>bound||error>=m||2n*((y[i]+m)/(2n*m))!==x[i])throw Error([t,i]);
   }
 }
}
```
