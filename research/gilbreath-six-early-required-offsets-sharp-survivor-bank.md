# A sharp bank of six early wanted offsets for 17 sieve survivors

Combine the eleven survivors in the [two-free-tail core check](https://github.com/eliottcassidy2000/math/blob/15d2d7debba9838fd569f733026ea216814b5ce2/research/gilbreath-five-shared-cores-two-terminal-gaps-free.md) with the six in the [translated 105-clock core check](https://github.com/eliottcassidy2000/math/blob/cd8208b4d1a8a1197d23531ea1212c8a68fe2735/research/gilbreath-105-clock-hulls-to-1300-excluded-to-10e15.md). Fix a single bank of named offsets from the earlier start. A site is eligible only if it is a required site of that survivor's core. Use trial factors at most 10,000. **The bank {0,86,164,212,372,480} catches all 17 survivors. Six offsets are necessary, and no bank of any size supported below offset 480 can catch them all.**

Proof: for each survivor, form the set of eligible offsets hit by a divisor at most 10,000. Under factor 1001 none can hit because these survivors passed all prime tests through 1000. Six survivor offset sets are pairwise disjoint, giving a packing certificate for the lower bound. For start 450909556756427, the smallest eligible offset hit is 480. The displayed bank attains both bounds together. In particular the farthest late factor in the earlier disparate lists is not actually necessary. This is an exact finite certificate for these survivor lists and factor cap, not a general assertion about how far a prime-window check must read.

Use the arrays of cores from the two linked reports as T0 and T1. Then run:
```js
const rows=[[0,0,"916958836459577"],[0,0,"768803923863887"],[0,0,"916303659667307"],[0,0,"450909556756427"],[0,1,"665088198507827"],[0,1,"40981089762707"],[0,1,"740937599535227"],[0,1,"303392822425787"],[0,1,"642987281960117"],[0,1,"699778805709077"],[0,1,"163228539106727"],[1,0,"204912706487477"],[1,0,"923496205560917"],[1,1,"987840390966677"],[1,1,"741905436271247"],[1,1,"393393556645337"],[1,1,"101219187692717"]],B=[0,86,164,212,372,480],disjoint=[2,3,6,12,13,15];
// T0 and T1 are the core lists in the two linked sources.
const A=rows.map(([j,i,s])=>(j===0?T0:T1)[i].flatMap(h=>{
 const n=BigInt(s)+BigInt(h);
 for(let p=1001n;p<=10000n;p+=2n)if(n%p===0n)return [[h,Number(p)]];
 return [];
}));
if(A.some(a=>!a.some(([h])=>B.includes(h))))throw Error("bank");
for(const [i,j] of disjoint.flatMap((i,k)=>disjoint.slice(k+1).map(j=>[i,j])))
 if(A[i].some(([h])=>A[j].some(([v])=>h===v)))throw Error("packing");
if(A[3].some(([h])=>h<480))throw Error("endpoint");

```
