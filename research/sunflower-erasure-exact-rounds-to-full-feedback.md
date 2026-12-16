# Exactly how many batches remove the sunflower erasure surcharge

For the [erasure-only disjoint sunflower](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md), suppose there are m≥2 petals, e located erasures and at least e+1 physical flags per petal. The reader must distinguish the all-zero center from the promise that precisely one petal is all ones. There are no wrong bits and no rereads.

**The minimum number of batches to attain the full-feedback total m+e is exactly 1+ceil(e/2), regardless of m.** If e>0 is even, a round-optimal opening queries one flag in every petal. If e is odd, it may leave exactly one petal untouched; touching all petals and leaving one out are the only possibilities. One petal alone needs one batch, independently of e. This is the exact point where the [fixed-round surcharge](https://github.com/eliottcassidy2000/abstract-structures/blob/fbdd5dfe5284b62a1643e125b73fbb4885672d60/abstract-concepts/sunflower-erasure-batches-all-round-asymptotic.md) stops, not its fixed-r asymptotics.

## Why an optimal-total opening never stacks reads in a petal

After any all-zero/erased opening, untouched petals and petals whose entire opening was erased remain possible. If s erasures were spent and k≥1 rivals survive, the remaining full-feedback lower bound is k+e−s. It follows by spending all remaining erasures on one survivor before allowing its first live answer, while each other rival also needs one live answer. Adequate stock persists: if a survivor spent d reads then all d were erased and d≤s, so at least e−s+1 physical flags remain there.

If an opening touches only k<m petals and reports all zeros with no erasures, the lower bound demands m−k+e further reads. At total m+e the opening therefore cost exactly k: one flag per touched petal. If all petals are touched, let j be the smallest number touched in any petal. If j>e the first batch alone exceeds m+e. Otherwise erase all j reads in that petal, give zeros elsewhere, and keep that rival alive. If S was the first-batch size, the total lower bound is S+1+e−j≥mj+1+e−j. For m≥2 this is larger than m+e whenever j>1. If j=1 the lower bound forces S=m. Thus even in branching strategies, every nonterminal opening at the optimal total uses exactly one physical flag per touched petal.

## Exact depth and parity

After reading one flag in k petals and seeing s erasures on a center-compatible branch, the residual parameters are (m−k+s,e−s). The cost remaining at budget m+e is exactly the unrestricted lower bound for that residual state when the survivor count is nonzero.

For an upper bound touch every petal. Zero erasures finish, one leaves a single petal that one more batch finishes, and at least two erasures leave a residual budget at most e−2. Induction proves the claimed depth. For the lower bound, e=0 and e=1 are direct. For e≥2, if the reader touches at least two petals, erase exactly two of their answers, leaving at least two rivals and e−2 erasures. By induction this needs another 1+ceil((e−2)/2) batches. If the reader touches just one, erase that answer instead, leaving the same m≥2 rivals and e−1 erasures, which is no easier. All lower-bound branches can be answered with all zeros on nonerased reads.

For opening parity, when e>0 is even, leaving any petal untouched lets one erasure preserve at least two rivals and deliver the odd budget e−1. That would require one extra batch beyond the optimum. When e is odd, leaving two or more untouched lets the no-erasure branch preserve at least two with the same e; they still require the original optimal number of batches. Leaving exactly one untouched works: the branches with zero, one, or at least two erasures leave, respectively, a single rival, a smaller even budget e−1, or a smaller budget e−2 or less. This proves the stated classification.

This fits the [one-erasure/two-erasure round split with lies](https://github.com/eliottcassidy2000/math/blob/c6f6a64bb1d33220a6264dd26953067284f6bd99/research/sunflower-two-round-optimality-and-first-erasure-gap.md) but is an erasure-only statement. The [located-erasure opening atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cf58f716eded85fb3047b8cff60207e8f1581cb8/concepts/guarded-computation/located-erasure-and-adaptive-batch-opening.md) separates total stock, first-round width, and depth; here the final two have an exact parity relation. The [pentagon-to-Petersen check](https://github.com/eliottcassidy2000/math/blob/3c93901903d0352656f87677585f674bdd05b78c/research/moore-cycle-to-petersen-one-fault-cut-checks.md) is a separate example of constraints surviving one feedback round. None of these establishes a prime packet.

## Replay

The recurrence enumerates every possible opener at the unrestricted optimum, checks the depth for m≤45 and e≤60, and checks rigidity away from the terminal one-batch cases.

```js

function rounds(m,e){
 const A=Array.from({length:m+1},()=>Array(e+1).fill(0)),K=Array.from({length:m+1},()=>Array(e+1).fill(null));
 for(let E=0;E<=e;E++)for(let M=1;M<=m;M++){
   if(M===1||!E){A[M][E]=1;K[M][E]=[M];continue;}
   let best=Infinity,opts=[];
   for(let k=1;k<=M;k++){
     let d=1;
     for(let s=0;s<=Math.min(k,E);s++)d=Math.max(d,1+A[M-k+s][E-s]);
     if(d<best){best=d;opts=[];} if(d===best)opts.push(k);
   }
   A[M][E]=best;K[M][E]=opts;
 }
 return [A,K];
}
const [A,K]=rounds(45,60);
for(let m=2;m<=45;m++)for(let e=1;e<=60;e++){
 if(A[m][e]!==1+Math.ceil(e/2))throw Error([m,e,"depth"]);
 if(K[m][e].join()!==(e%2?[m-1,m]:[m]).join())throw Error([m,e,"opening"]);
}
```
