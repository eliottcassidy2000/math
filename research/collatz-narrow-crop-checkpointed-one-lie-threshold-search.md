# Checkpointed one-lie threshold search on literal narrow merger crops

[Hadamard’s factored threshold construction](https://github.com/eliottcassidy2000/math/blob/4b797375db04d99178d9c743646e6e7c72885af1/research/collatz-consecutive-merger-rail-factored-threshold-locators.md) supplies three distinct cells in every gap of a consecutive bank of 2G candidate orders on either signed rail, on infinitely many starts. The same square crop works here, with the same physical cells. Its fixed lower bound remains 3G. We improve the adaptive upper bound, without assuming a cell detects breaks in more than one pair.

Let L=ceil(log₂(2G)), and let R be the least integer with floor((R−1)²/4)≥L. There is a deterministic procedure that **identifies the full order** in at most L+R physical cell reads even with one fault, using no cell twice. In particular the bound is log₂G+2√(log₂G)+O(1). This is an upper bound, not an asserted optimum or a theorem for density-one starts.

## Algorithm and proof

Use ordinary balanced threshold search, but checkpoint the containing interval after blocks of lengths R−2i for i=1,2,… as long as these are positive (truncate the last block as needed). Their sum is floor((R−1)²/4). At each checkpoint use one extra read for each new boundary, at most two. An inherited boundary was already certified. If the claimed interval is wrong, a search answer since the previous checkpoint used the only lie, so a new boundary check must fail. A failed check, whether due to the search or the check itself, proves that the lie is spent. Roll back just to the previous certified interval and finish with unprotected balanced search.

If no checkpoint fails, at most L search bits and two per block were used, which is at most L+R. If the first failure occurs at block i, the abandoned block cost at most R−2i search bits, validation used at most 2i bits in total, and the uninterrupted prefix together with correct search after rollback uses at most L search bits. Thus the same bound holds. A threshold is queried at most once while being searched within a block, at most once to confirm its boundary, and at most once after rollback. No threshold from a completed block is queried by later searches inside the certified interval. This fits the three distinct cells per gap without extra physical width.

Exact replay across every candidate and every possible position of the single fault gives worst counts 11, 14, 16 and 19 for G=16,64,256,1024 respectively. The earlier double-query bound at those sizes is 11,15,19,23. These are worst counts of this procedure, not lower bounds. For small cases retain the minimum of either construction.

## Decoder replay

Each threshold k is represented by a list of three physical gap cells from Hadamard's construction; the simulator answers its true bit z<k and optionally flips a single issued response.

```js
function run(G,z,lie){
 const L=Math.ceil(Math.log2(2*G));
 let R=1;while(Math.floor((R-1)**2/4)<L)R++;
 let q=0;const used=new Map();
 function read(k){const m=(used.get(k)||0)+1;used.set(k,m);if(m>3)throw Error("fourth copy");return (z<k)!=(++q===lie);}
 let lo=0, hi=2*G-1;
 function one(){let k=lo+Math.floor((hi-lo+1)/2);if(read(k))hi=k-1;else lo=k;}
 for(let i=1;lo<hi;i++){
   const oldLo=lo,oldHi=hi,b=R-2*i;
   if(b<=0)throw Error("depth");
   for(let j=0;j<b&&lo<hi;j++)one();
   if((lo>oldLo&&read(lo))||(hi<oldHi&&!read(hi+1))){
     lo=oldLo;hi=oldHi;
     while(lo<hi)one();
     break;
   }
 }
 if(lo!==z||q>L+R)throw Error("decoding");
 return q;
}
for(const G of [2,3,4,8,16,17,32,64,256,1024]){
 let m=0;for(let z=0;z<2*G;z++)for(let e=0;e<=2*Math.ceil(Math.log2(2*G))+5;e++)m=Math.max(m,run(G,z,e));
 console.log(G,m);
}
```
