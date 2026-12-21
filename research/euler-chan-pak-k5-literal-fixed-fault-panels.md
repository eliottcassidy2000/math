# Literal fixed K5 fault panels at 26, 34, and 38 reads

The [K5 full-bank reserve](https://github.com/eliottcassidy2000/math/blob/a1d380850e91641a9e30dd67b332608d9dc1869e/research/shannon-chan-pak-k5-full-bank-pair-reserve.md) gave [nonconstructive bounds](https://github.com/eliottcassidy2000/math/blob/42dd846fc5a2d365d9da92ae5fd26e00f39c5fd6/research/euler-chan-pak-k5-fixed-fault-banks-from-pair-reserve.md) of 35,44,48. Verified fixed panels improve these to **26** reads for one silent lie, **34** for two, and **38** for two lies plus one announced erasure. No probe depends on an answer, and every physical mask is distinct.

The exact minimum distances are 3,5,6, attained at 27,10,8 unordered pairs of cores respectively. For e wrong bits and s erasures, distance 2e+s+1 ensures unique decoding: discard erased coordinates and choose the unique codeword with at most e disagreements.

## Exact masks and independent replay

Prepend the [bank compiler](https://github.com/eliottcassidy2000/math/blob/87503a92ec0a71f60c1ce8ba8362d60b02916ebb/research/shannon-chan-pak-k5-ten-adaptive-strong-border-query-budget.md). For each fixed panel the verifier checks membership in the sparse bank and all 523,776 pairwise distances. Any truth-column complement used in compiling the bank is applied to the corresponding read before decoding; it does not alter distance.

```js
const panels=[[3,[532537,18088,616976,182592,828419,33896,264464,2368,286745,433184,36994,16416,180280,11283,525332,267904,20768,163990,6249,1224,107568,66122,3219,811056,299112,16707]],[5,[540936,116741,827456,196800,229472,74753,24580,17344,426245,78858,656672,13840,213153,131460,221440,90305,263331,656676,639296,787842,538176,395300,1412,88256,25364,200896,246276,11280,143440,393344,217098,17969,16712,590596]],[6,[794770,22914,100384,143561,663744,312066,9097,165024,794691,524677,562178,91152,262442,40032,4696,25001,17976,262793,399648,549130,169224,99264,598544,229540,9236,35861,676368,8544,42133,330371,6156,220192,147603,786578,33057,18088,155673,525313]]];
const truth=new Map(compile(5).B.map(({mask,y})=>[mask,y]));
for(const [min,M] of panels){
 if(new Set(M).size!==M.length||M.some(x=>!truth.has(x)))throw Error("physical bank");
 const B=Array.from({length:1024},(_,i)=>M.reduce((z,q,j)=>
 z|((truth.get(q)>>BigInt(i)&1n)<<BigInt(j)),0n));
 const D=Array(M.length+1).fill(0);
 for(let a=0;a<B.length;a++)for(let b=0;b<a;b++){
  let x=B[a]^B[b],k=0;while(x){x&=x-1n;k++;}D[k]++;
 }
 if(D.findIndex(x=>x>0)!==min||D[min]!==({3:27,5:10,6:8})[min])throw Error(D);
}
```

The panels are explicit upper bounds rather than claims of optimal fixed lengths. The model reads the mod-four path bit after a strong collar, not the full Hamilton count or a rank-distance measurement.
