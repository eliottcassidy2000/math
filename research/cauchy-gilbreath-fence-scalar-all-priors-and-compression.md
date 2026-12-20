# Every proper prior has the same lossless fence modulus

In the [scalar repair-tree decoder](https://github.com/eliottcassidy2000/math/blob/c87aa766a6aae02198408f1fef90baea707cbada/research/nemenyi-gilbreath-fence-difference-lossless-modulus-and-cutoffs.md), observe D=X61−X71. Its noise masses C(r) have full support −43,…,17 and are strictly log-concave by exact integer replay. The hypotheses shift that noise by +1 and −1. The established lossless answer 63 does not depend on the original 1:2 prior:

* For **every** prior 0<π<1 on the +1 join, the smallest modulus preserving the integer Bayes error is 63.
* The coarsest deterministic read preserving Bayes error for **all** priors has exactly 61 categories, not 63: merge the two certainly-minus outcomes, and separately the two certainly-plus outcomes. Its minimum fixed binary code length is 6. For one known prior, a single threshold bit suffices.
* For 0<π≤1/2, every modulus from 5 through 62 is the **first to improve on the blind majority guess** for a nonempty open interval of priors. For the original π=1/3 this is 19. At modulus 62 one plus-only residue remains; smaller moduli have none.

## Why the lossless threshold is prior-independent

The likelihood ratio C(d−1)/C(d+1) is strictly increasing on the 59 overlap outcomes −42,…,16: it is the product of two successive inverses of the strictly decreasing ratios C(r+1)/C(r). The two outcomes before that interval have ratio zero; the two after it have ratio infinity. Hence any proper prior produces one strict minus interval and one strict plus interval to its right, possibly separated by a **single tied outcome**. Both extreme intervals contain at least two outcomes. The set of differences positive-region minus negative-region is therefore either 1,…,62 or 2,…,62. A residue read can be Bayes-lossless only if no residue wraps a strict plus and a strict minus together, since summing observations with opposite Bayes advantages lowers the sum of positive advantages. For every modulus 2,…,62 there is such a conflicting difference equal to the modulus; modulus 1 also mixes everything. Modulus 63 is injective on the original 63 outcomes.

Two observations can be merged simultaneously for all priors exactly when their likelihood ratios coincide: otherwise choose prior odds strictly between the two ratios. This proves the minimal 61-category read. It is different from the [full integer ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/62650dd4c49fc1d342132fab487edea7ba812798/abstract-concepts/gilbreath-fence-exact-bayes-integer-readout.md), which is a more informative observation before any compression.

## Which modulus first helps at a given prior?

Write C_m for periodized noise masses and R_m=max C_m(r)/C_m(r+2), with infinity when the numerator is positive and the denominator zero. A strict gain against blindly choosing the −1 join occurs iff π>1/(1+R_m). The exact replay below verifies that every m from 5 to 62 is a new **strict** record in R_m, after R_1 through R_4 equal one. Consequently each is the first useful modulus for priors between its own threshold and the preceding record's threshold. Example critical priors, rounded:
```
m= 5    0.4999995871
m=15    0.3962031895
m=19    0.3291397478
m=25    0.2344722642
m=29    0.1804453069
m=42    0.0582424017
m=61    0.0004542707
m=62    0
```
This uses the [pinned exact coefficient list](https://github.com/eliottcassidy2000/abstract-structures/blob/5d2c5024d3e1ad7a082de8076df97e1e3345e6e7/abstract-concepts/gilbreath-fence-smallest-scalar-difference-modulus.md). Give its CSV list to the exact replay:

```js
function check(csv){
 const a=csv.trim().split(",").map(BigInt);
 if(a.length!==61||a.some(x=>x<=0n)||a.some((x,i)=>i&&i<60&&x*x<=a[i-1]*a[i+1]))throw Error("noise");
 let N=1n,D=1n;
 for(let m=1;m<=62;m++){
   const v=Array(m).fill(0n);a.forEach((x,i)=>{v[i%m]+=x;});
   let A=0n,B=1n;
   for(let r=0;r<m;r++){
    const x=v[r],y=v[(r+2)%m];
    if(x>0n&&(y===0n||x*B>A*y)){A=x;B=y;if(!B)break;}
   }
   if(m<=4?A!==B:A*D<=N*B)throw Error(m);
   if((m===62)!==(B===0n))throw Error("support");
   N=A;D=B;
 }
}
```

This is a decision law for an abstract CRT fence repair. It does not establish a consecutive-prime run.
