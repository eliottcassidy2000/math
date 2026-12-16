# Sunflower flags: two rounds suffice for one located erasure, not two

In the centered sunflower game, distinguish the all-zero center from any of m rivals. A rival's ones are on the shared core of s distinct flags and on its own private petal. At most t reports are wrong, at most e reports are erased at marked locations, and no flags can be reread. The [fixed and fully adaptive formulas](https://github.com/eliottcassidy2000/math/blob/600765b3a7491185886aa96c5985c798fe52f59f/research/weil-centered-sunflower-false-flags-and-located-erasures.md) assume each core-plus-petal difference has at least D=2t+e+1 flags.

**Two-round theorem.** If e≤1, two batches always attain the fully adaptive cost. At e=2, this can fail even with no shared flags: three petals of five flags each, one lie and two located erasures have optimal costs **15 fixed, 10 in two batches, and 9 in three**.

## Proof for at most one erasure

If s≥t+e, the fixed and adaptive formulas already agree. Otherwise the adaptive cost is m(t+1)+t+e. Read all s core flags and exactly t+1 flags from each petal in the first batch. Stock permits this since each petal has at least D−s>t+1 flags.

Let w be the number of ones reported on the private petals, z the number of zeros on the shared core, w_i the ones in petal i, and q_i its erasures. A rival i is possible only if its mismatch count z+w+t+1−2w_i−q_i is ≤t, that is,

    2w_i+q_i ≥ w+z+1.

Two distinct rivals satisfying this would require at least 2w+2z+2, but their left sides sum to at most 2w+1. Hence at most one rival remains, regardless of which first batch flags went missing. If both the center and one rival survive, the pair needs at most t+e−s fresh reads: with q total first-batch petal erasures and q_c core erasures, the two first-batch lie counts sum to s+t+1−q_c−q_i+2(w−w_i). The number of new differing reads required is therefore D−s−(t+1)−(q−q_i)−2(w−w_i), at most t+e−s. The unused petal slots supply these reads. The cost is at most s+m(t+1)+(t+e−s), meeting the adaptive lower bound. If no rival or no center survives, stop.

## Two erasures can force a third round

Use three disjoint five-flag petals, e=2,t=1. If the first batch is two flags per petal, at most one rival survives except when two erasures hit different petals and every other answer is zero. One-survivor branches can be resolved with at most three fresh flags, by the pair formula from the proof. In the exceptional branch the center has one lie left, the two surviving rivals each have zero, and both erasures are spent. In one batch this requires two fresh flags in *each* surviving petal. With two more rounds, query one flag in one survivor's petal. A zero rules out that rival and leaves at most two more reads in the other petal. A one rules out the other rival, spends the center's last lie, and leaves at most one more read. Thus three batches achieve nine, as predicted by the full adaptive theorem.

To rule out improving two batches by a different opening, these are the minimax totals by first-batch size 0 through 15:

    15,15,13,13,11,11,10,11,11,11,12,13,13,14,15,15.

There are only 6³=216 first-batch multiplicity vectors. The unique optimal one is (2,2,2), before naming interchangeable flags. For each vector, enumerate counts of zeros, ones and erasures in each petal. If the center is feasible, the remaining cost is the sum over feasible rivals of their required private distances; there are no shared flags. This exactly computes an adaptive choice of a single final batch, not an arbitrary decision tree.

The [located-erasure opening atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/cf58f716eded85fb3047b8cff60207e8f1581cb8/concepts/guarded-computation/located-erasure-and-adaptive-batch-opening.md) separates more opening flags from more rounds. The [Petersen cut checks](https://github.com/eliottcassidy2000/math/blob/3c93901903d0352656f87677585f674bdd05b78c/research/moore-cycle-to-petersen-one-fault-cut-checks.md) give a distinct example where feedback depends on what the first batch preserves. The [equal-Hamming-metric example](https://github.com/eliottcassidy2000/math/blob/efb452898550ec82a1a382c1e3c646a66f63bd3b/research/gilbreath-partial-sharing-equal-hamming-metric-different-read-cost.md) warns that this calculation uses the sunflower's physical contact types, not just distances between hypotheses. The three-petal example is an abstract model, not a prime-packet or a Gilbreath witness.

```js
function two(s,P,t,e){
 const m=P.length,A=[s,...P],D=2*t+e+1;
 function* splits(n){for(let r=0;r<=n;r++)for(let u=0;u<=n-r;u++)yield [r,u,n-r-u];}
 function* pick(a,k,i=0,b=[]){if(i===a.length){if(!k)yield b.slice();return;}for(let n=0;n<=Math.min(a[i],k);n++){b.push(n);yield*pick(a,k-n,i+1,b);b.pop();}}
 function tail(a,d,q,max){
   if(d[0]>t)return 0;
   const need=P.map((_,i)=>d[i+1]>t?0:2*t-d[0]-d[i+1]+1+q);
   if(!need.some(Boolean))return 0;
   let b=Infinity;
   for(let c=0;c<=a[0];c++){
     const p=need.map(x=>Math.max(0,x-c));
     if(p.every((x,i)=>x<=a[i+1]))b=Math.min(b,c+p.reduce((a,b)=>a+b,0));
   }
   return b;
 }
 let out=[];
 for(let k=0;k<=D+(m-1)*Math.max(0,D-s);k++){
   let best=Infinity,open=[];
   for(const b of pick(A,k)){
      const a=A.map((v,i)=>v-b[i]);let w=0;
      function go(i,d,q){
        if(d[0]>t||w+k>best)return;
        if(i===A.length){w=Math.max(w,tail(a,d,e-q));return;}
        for(const [r,u,z] of splits(b[i]))if(q+r<=e){
          go(i+1,d.map((v,j)=>v+(j>0&&(i===0||j===i)?z:u)),q+r);
        }
      }
      go(0,A.map(()=>0),0);
      if(w+k<=best){if(w+k<best){best=w+k;open=[];}open.push(b);}
   }
   out.push([k,best,open]);
 }
 return out;
}
const out=two(0,[5,5,5],1,2);
if(out.map(x=>x[1]).join()!=="15,15,13,13,11,11,10,11,11,11,12,13,13,14,15,15")throw Error("frontier");
if(JSON.stringify(out[6][2])!=="[[0,2,2,2]]")throw Error("opening");
```
