# A gcd law for one unchanged feedback rule at multiple binary cuts

[Heraclitus's transport identity](https://github.com/eliottcassidy2000/math/blob/5f654913d4e022501d202ea1c8244169bb428e39/research/heraclitus_gilbreath_adjacent_cut_feedback_transport_20261215.md) tells how to change the feedback law when sliding a binary cut. Here is the complementary exact left-boundary restriction if the law must not change. This uses the same physical terminal trace at every cut, not independent algebraic feasibility at each cut.

Fix a dyadic duration T. Work over F₂ and write z=1+t, so modulo t^T the z-coordinate clock has z^T=1. Write the incoming trace polynomial at the base cut as C=Σ_(i<T)c_i z^i. Let D be a nonempty collection of positive cut shifts d≤T within the suffix, let m=max D, and let b_j be the first m initial bits removed in order. Assume the corridors are genuinely binary and the fixed affine feedback R=hC+q, with h a unit, holds at the base cut.

**All shifts in D satisfy the same feedback with the same terminal word if and only if both conditions hold:**

1. The z-coordinate word (c_0,…,c_(T−1)) repeats a block u of length g=gcd(D), truncated at T.
2. For 0≤j<m, the deleted bits satisfy b_j=u_[−1−j]+u_[T−1−j], with subscripts taken modulo g.

This also passes every positive multiple of g up to m. For any specified deleted prefix that passes this compatibility test, exactly 2^gcd(T,g) incoming words pass the left test. Enforcing the base feedback against the observed initial suffix and the actual binary/integer dynamics can only reduce this count. If g divides T the deleted prefix is all zero. If T=8 and D={3,6}, on the other hand, the nonzero prefix 110110 passes the left test, with two incoming words. Adding shift 4 forces g=1 and rules out that prefix.

## Proof

The incoming trace at shift d is z^d C+Σ_(j<d)b_j z^(d−1−j). The terminal trace is unchanged; since h is invertible, the same rule holds exactly when this equals C. Reduce in F₂[z]/(z^T−1) and read its coefficients. At positions d≤i<T it gives c_i=c_(i−d). In the first d positions it gives b_j=c_(d−1−j)+c_(T−1−j). 

Take the smallest shift s. Its internal equalities make the length-T word the truncation of a repeating s-block. Compare the deleted-bit formula for s and any shift d on the first s deleted bits. The shared second term cancels, so c_(s−1−j)=c_(d−1−j) for 0≤j<s. That says the s-block is invariant under cyclic shift by d mod s. Doing this for each d says precisely that the block repeats with length g. The deleted-bit formula for the largest shift then gives condition 2. Conversely these conditions imply the internal equalities and low-position formulas for every shift divisible by g and at most m.

For a specified prefix that passes, its first g coordinates determine the cyclic difference of u and its rotation by T. Its kernel consists of blocks constant on each orbit of this rotation, of which there are gcd(T,g). The other deleted bits only repeat the first g, so a nonempty fiber has the stated size.

## Replay

Over periods up to eight, compare the cyclic polynomial test and gcd rule for all pairs of shifts and every possible deleted prefix. There are 3,696 comparisons; the algebraic criterion itself addresses any number of selected shifts. No claim about the availability of binary corridors in consecutive primes.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0;
for(const T of [1,2,4,8])for(let d=1;d<=T;d++)for(let e=d;e<=T;e++){
 const g=gcd(d,e), mask=(1<<T)-1, max=1<<e, got=Array(max).fill(0);
 function rot(v,k){return ((v<<k)|(v>>(T-k)))&mask;}
 function rev(x,k){let y=0;for(let j=0;j<k;j++)y=y*2+((x>>j)&1);return y;}
 for(let c=0;c<=mask;c++){const q=c^rot(c,e), p=c^rot(c,d);
   if(q>>e || p>>d)continue;
   const b=rev(q,e);
   if((b&((1<<d)-1))!==rev(p,d))continue;
   got[b]++;
 }
 for(let b=0;b<max;b++){
   let t=0;
   for(let u=0;u<(1<<g);u++){
     let v=0;for(let j=0;j<e;j++)v|=(((u>>((g-1-(j%g)+g)%g))^(u>>(((T-1-j)%g+g)%g)))&1)<<j;
     if(v===b)t++;
   }
   if(t!==got[b]||(t!==0&&t!==(1<<gcd(g,T))))throw Error([T,d,e,b,t,got[b]]);
   checks++;
 }
}
console.log(checks);
```
