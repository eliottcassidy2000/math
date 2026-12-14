# A free odd-bucket move raises the fixed insurance floor to 44

The [43-lane extension barrier and 56-lane protected witness](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) use that t extra lanes can improve the surviving guarantee by at most 2t. For one fixed set of extra reads, chosen before which old lane will be erased is known, the published 35-lane layout in fact needs **at least 44 lanes**. The new distinction is that a nonconstant read in an odd bucket affords one free pair move.

Retain the old meet-closed 35-lane transcript Q, and choose the missing old bit value that realizes the old minimum 19 after erasure of either 40 or 248. The parity of every old bucket is now fixed in this comparison. The two 19-minimum patterns have disjoint sets of even buckets: in the [erasure calculation](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) each inverse column has weight 16, and their XOR has weight 32. Consequently every bucket is odd in at least one of the two patterns.

Suppose t≥1 distinct extra lanes are read. Their restriction to the old kernel is full-rank because Pascal rows are independent. If one extra row varies on an old odd bucket, choose two cells in that bucket giving different values on the row. Start an old minimum completion with its representative at one of those two cells. Toggling the pair does not change its weight. The extra-column image of that pair is nonzero, so extend it to a basis of t images of old kernel generators, each a within-bucket pair. To produce the actual extra read values, use the free pair first if its coefficient is one. Then use at most t−1 remaining pairs, each costing at most two. The new minimum therefore is at most 19+2(t−1) in this erasure case.

Every extra row varies on at least one old bucket: the buckets partition all cells here; otherwise the row would be a linear combination of old rows (the bucket indicators span the same space). That bucket is odd after at least one of the two losses. So a single fixed choice of t extra lanes permits a legal completion of weight at most 19+2(t−1) for *some* allowed loss. At t=8 this is only 33, proving the 44-lane floor. The argument does not rule out a different 37–43-lane layout or an adaptive eight-lane repair chosen **after** the erased lane is known.

As a check on adaptive equality, if exactly eight added reads can repair a specified one of the two bad losses, every row must be constant on every odd bucket for that loss. The candidate inventories have sizes 48 and 57 and are disjoint. This necessary screen does not prove existence. The [two-erasure extension bound](https://github.com/eliottcassidy2000/math/blob/8b4a0262eb546a428426407eed22dfba5573e230/research/gilbreath_pascal_near_saturation_matching_and_erasure_extension_barrier_20261214.md) of 51 total remains separate. This is a free-input completion limit, not a prime wall theorem.

Append this replay to the old erasure note. It checks all 477 possible extra rows, and the two dark-bucket patterns.

```js

const groups=new Map;
for(let v=0;v<512;v++){
 const sig=Q.filter(u=>sub(v,u)),m=sig.length?sig.reduce((a,b)=>a&b):-1;
 if(!groups.has(m))groups.set(m,[]);groups.get(m).push(v);
}
// For the calibration, every added read individually respects the pair-flip model.
// Its restriction is nonconstant on at least one old fiber by row independence.
let varying=0, minimum=Infinity;
for(let u=0;u<512;u++)if(!Q.includes(u)){
 let a=0;for(let F of groups.values())if(F.some(v=>sub(v,u))&&F.some(v=>!sub(v,u)))a++;
 if(!a)throw Error("row dependence");varying++;minimum=Math.min(minimum,a);
}
if(groups.has(-1)||varying!==477||Math.max(...erasure.map(a=>a[1]))!==16||worst2!==32)throw Error("fixture");
console.log({varying,minimum,singleFloor:n+Math.ceil(16/2),doubleFloor:n+Math.ceil(32/2)});


let eligible=[[],[]],caseM=[40,248].map(u=>cols[Q.indexOf(u)]);
if(pc(caseM[0]&caseM[1])!==0)throw Error("not disjoint");
for(let u=0;u<512;u++)if(!Q.includes(u)){
 let mask=0n;
 for(const [f,F] of groups)if(F.some(v=>sub(v,u))&&F.some(v=>!sub(v,u)))mask|=1n<<BigInt(Q.indexOf(f));
 for(let j=0;j<2;j++)if((mask&caseM[j])===mask)eligible[j].push(u);
}
console.log(eligible.map(E=>[E.length,E]));

if(eligible[0].length!==48||eligible[1].length!==57||eligible[0].some(x=>eligible[1].includes(x)))throw Error("adaptive screen");
```
